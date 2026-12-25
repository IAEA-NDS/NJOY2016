module errorm
   ! provides error for NJOY2016
   use locale
   implicit none
   private
   public errorr

   ! global variables

   ! user input quantities
   integer::nendf,npend,nout,nin,ngout,nstan
   integer::ngoutu,nscr5
   integer::matd
   integer::ign
   integer::iprint
   integer::irelco
   integer::iread
   integer::mfcov
   integer::irespr
   integer::legord
   integer::ifissp

   real(kr)::tempin

   integer::nitape,notape

   integer::mfd,mtd

   ! scratch files
   integer::nscr1,nscr2,nscr3

   ! group structure
   integer::ngn
   real(kr),dimension(:),allocatable::egn

   ! weight function
   integer::iwt
   integer::mwtf
   real(kr) eb,tb,ab,ec,tc,ac
   real(kr),dimension(:),allocatable::wght

   real(kr)::za,awr
   integer::imode
   integer::mf32,mf33
   integer::nunion
   integer::nresg
   integer::nga
   integer::lct4,lct34,ltt4,ltt34
   real(kr)::ety1,ety2
   real(kr)::emaxx,eltt4

   ! fission spectrum processing
   real(kr)::eclo,echi,efmean
   integer::mffis,igflag,ncove,ncovl
   integer::nendf2

   ! scattering radius uncertainty
   real(kr)::dap,dap3(10)
   integer::isr,isru

   integer,parameter::nenimx=5000
   integer::neni
   real(kr),dimension(:),allocatable::eni

   integer::nlump
   integer::nlmt=50
   integer,dimension(:),allocatable::lmt
   integer,dimension(:),allocatable::lump
   integer,dimension(:),allocatable::iga

   integer,parameter::nmtmax=150
   integer::nmt,nmt1,mats(nmtmax),mts(nmtmax)
   ! added (DLA, IAEA, 30 Nov 2026): mt1 derived when missing in mf33
   ! (see addmt1): nc1 components mt1c, nendf0 = original endf unit
   integer::nc1,nendf0
   integer::mt1c(nmtmax)

   integer::mzap(nmtmax)
   integer::lfs
   ! added (DLA, IAEA, 30 Nov 2026): mf40, one reaction entry per
   ! subsection (mt, final state): mzap = izap of the product, mlfs =
   ! lfs, c2zap = c2 (izam) of the gendf section of the product, written
   ! in c2 of the output mf3 and mf40 sections; c2gend = c2 of the last
   ! gendf section found by rdgout
   integer::mlfs(nmtmax)
   real(kr)::c2zap(nmtmax)
   real(kr)::c2gend

   integer,parameter::nkmax=50
   integer::nek
   real(kr)::ek(nkmax)

   integer,parameter::nasmax=5
   integer::nas
   integer,dimension(nasmax)::matb,mtb,matc,mtc

   real(kr)::sigz(10)
   integer::nsigz

   real(kr),dimension(:),allocatable::flx,sig,cov
   real(kr),dimension(:),allocatable::un
   real(kr),dimension(:,:,:),allocatable::akxy
   real(kr),dimension(:),allocatable::cff,cfg,cgg
   real(kr),dimension(:),allocatable::cee,cef,ceg,ctt
   real(kr),dimension(:),allocatable::ufg,uef,ueg,uff,ugg,uee,utt
   real(kr),dimension(:),allocatable::cflx
   real(kr),dimension(:,:),allocatable::csig

   integer,parameter::ngmax=2501 ! max number groups in union grid
   integer,parameter::lomax=10   ! max legendre order
   ! (DLA, IAEA, 30 Nov 2026): plele, u1lele, egtlgc, matrixin and
   ! matrixej removed; replaced by grpav4/rdmf4/u1mex (mf34 -> mt251)
   integer::nr,nbt(20),jnt(20)

   ! globals for resonance processing
   integer::ifresr,ifunrs
   integer::nj,nis,lfw,nls,lrf,nro,naps,nsrs,nvs1
   integer::mpar,npar,il2,il3,nrb,lru,nlrs,lcomp,nls1,lptr
   integer::isrr,ier
   integer::nscr6
   integer::ll
   integer::nlspepi(20)
   real(kr)::ap,arat,ra,spifac,cwaven
   real(kr)::abn,ehr,elr,ehg,elg,spi,ral,apl
   real(kr)::ajmin,gj(10),diff
   ! mf32 errorj method at tempin: sig_g(tempin)/sig_g(tlow) factors of
   ! the group sensitivities (rpx32t), original gendf unit (DLA, IAEA,
   ! 1 Dec 2026)
   real(kr),dimension(:,:),allocatable::fct32,fcm32
   integer::ngout0=0
   ! rpxlc12 finite-difference sensitivities (DLA, IAEA, 2 Dec 2026): the
   ! resonance sums of ggrmat/ggmlbw without the perturbed resonance
   ! (b index rmc_res) are stored per energy point of rpendf in the first
   ! call for that resonance (rmc_fill) and reused for its other
   ! perturbations, which only add the term of that resonance.
   logical::rmc_use=.false.,rmc_fill=.false.
   integer::rmc_res=0,rmc_pt=0,rmc_npt=0,rmc_in=0
   ! (DLA, IAEA, 3 Dec 2026) total width of the resonance whose
   ! sensitivities are being computed in rpxlc12 (0: not known); used
   ! for the er step and for the grid of rpendf around the resonance
   real(kr)::rgam=0
   ! (DLA, IAEA, 3 Dec 2026) upper limit of the doppler broadening of the
   ! mf32 sensitivities (ndop>0): top of the resolved range (largest eh
   ! of the lru=1 ranges, at most 6.5 MeV), as in broadr (the pendf of
   ! reconr gives this energy in mf2 and broadr broadens up to it); set
   ! in rdumrd2
   real(kr)::ebrd=0
   integer,parameter::rmc_nw=128
   real(kr),dimension(:,:),allocatable::rmc_v
   real(kr),dimension(:),allocatable::rmc_e

   integer,parameter::ndig=6

   integer::nscr4

   ! mf34/mt2 -> mt251 (elastic mu-bar, laboratory system)
   ! added (DLA, IAEA, dlopezaldama@gmail.com, 30 Nov 2026)
   ! lmxp 20 -> 32 (DLA, IAEA, 1 Dec 2026): JENDL-5 and JEFF-4.0 Pb
   ! give mf34 up to l=23 (in cm: all orders enter the lab mu-bar)
   integer,parameter::lmxp=32    ! max mf34 legendre order used
   integer,parameter::mxu1=64    ! max order of the exact U_1m
   integer::nl34                 ! nl of mf34/mt2
   integer::lct11                ! lct of the mf34 (1,1) sub-subsection
   integer::lctlo,lcthi          ! range of lct of mf34 l,l1>=1 blocks
   integer::lfr34                ! frame used for mf34 (1 lab, 2 cm)
   integer::lmx34                ! max legendre order used for mt251
   integer::li4,lvt4,iso4        ! mf4/mt2 flags (iso4=1 isotropic)
   integer::ne41,ne42            ! mf4 legendre / tabulated energies
   integer::nr41,nr42
   integer::nbt41(20),jnt41(20),nbt42(20),jnt42(20)
   integer::nnrm4                ! tabulated mf4: renormalized energies
   integer::nout4                ! union groups outside the mf4 range
   integer::nnegm                ! union groups with negative mu-bar
   real(kr)::awr4,dnrm4,u1m(0:mxu1)
   ! added (DLA, IAEA, 1 Dec 2026): mf34 reaction mt34 (2 or 51) and
   ! output mt mto34 (251 for mt2, as the lanl code; 254 for mt51, an
   ! mt not used by ENDF-6 nor by NJOY: lab mu-bar of the first
   ! inelastic level), q34 = QI of mt34 (0 for mt2)
   integer::mt34=2,mto34=251
   ! added (DLA, IAEA, 1 Dec 2026): optional entries 8-10 of card 7
   ! (order: ireg, mt34, il0; mt34 is declared above); the highest lab
   ! Legendre order for mfcov=34 is legord (4th entry, default 1)
   ! ireg   = regularization of invalid correlation matrices of the
   !          joint matrix (jntcov; mfcov=34: cov34j, covout): 0 = none
   !          (lanl, default); 1 = eigenvalue shift; 2 = nearest
   !          correlation matrix (DLA, IAEA, 8 Dec 2026)
   ! il0    = cross section - angle correlation (mf34 l=0 blocks):
   !          0 none (lanl, default); 1 the (0,l) blocks in mf34/mt291;
   !          2 covariance of sigma*a_l (mt295/296), with the mf33 tape
   !          on nin written by a mfcov=33 run with il0=2 (fine union
   !          grid, DLA, IAEA, 3 Dec 2026)
   ! epsreg = eigenvalue threshold (relative to the largest one) for the
   !          warning on non positive semi-definite correlation matrices
   !          and margin of the regularization
   integer::ireg=0,il0=0
   ! il0=2 (DLA, IAEA, 3 Dec 2026): mts34 = output mt of sigma*a_l
   ! (295 for mt2, 296 for mt51; 297-298 reserved for mt52-53, as
   ! 293-294 for a_l and 255-256 for mu-bar), mt numbers not used by
   ! ENDF-6 nor by NJOY.  From the nin tape (mfcov=33, il0=2): ngu34
   ! groups eu34 (the fine union grid U), the mf3 cross section su34 and
   ! the relative mf33 covariance xu34 of mt34 on U.  iu34(ju): index
   ! in U of the union group ju of this run.  Group results: sg34(l,G)
   ! = sigma*a_l (l=0..nlab34), gs34 the blocks (l,l1), l<=l1.
   integer::mts34=295,ngu34=0,nxl034=0
   integer,dimension(:),allocatable::iu34
   real(kr),dimension(:),allocatable::eu34,su34
   ! fu34: union flux int phi dE of mubgrp (same panels and quadrature
   ! as wunion; the grpav flux of a steep weight, e.g. the iwt=6 fusion
   ! tail above 14 MeV, can differ by ~1 %)
   real(kr),dimension(:),allocatable::fu34
   ! lgrpav: union-group averages from the pendf (grpav, ngout=0) with
   ! the weight function of the input (DLA, IAEA, 3 Dec 2026)
   logical::lgrpav=.false.
   ! lpgnd: npend and ngout given (mfcov=33, 34): union-group values
   ! from the pendf (grpav) normalized to the gendf group averages
   ! (DLA, IAEA, 7 Dec 2026)
   logical::lpgnd=.false.
   real(kr),dimension(:,:),allocatable::xu34,sg34
   real(kr),dimension(:,:,:),allocatable::gs34
   ! gx34: relative covariance of sigma of mt34 in the user groups (the
   ! (0,0) block of mt291 with il0=2)
   real(kr),dimension(:,:),allocatable::gx34
   ! added (DLA, IAEA, 2 Dec 2026): entries 3-4 of card 3: ndop = 0
   ! (default): mf32 sensitivities at 0 K, scaled by
   ! sig_g(tempin)/sig_g(tlow) (rpx32t); ndop>0: doppler-broadened to
   ! tempin, kernel to +-ndop doppler widths, at least npg points per
   ! group (ndop<0: ndop=6, npg=20; npg<=0: 20; npg<=100)
   integer::ndop=0,npg=0
   real(kr)::awr32=0   ! awr of the mf32 material (head of mf32)
   ! cache of rpxgrd (weights of one energy grid)
   integer::dgr_n=0,dgr_m=0
   real(kr)::dgr_key=0,dgr_t=0
   integer,dimension(:),allocatable::dgr_i,dgr_p,dgr_g
   real(kr),dimension(:),allocatable::dgr_e,dgr_f,dgr_w,dgr_d
   ! tabulated weight for dopwt (iwt=1,5,8,9)
   logical::dopt_ok=.false.
   integer::dopt_n=0
   real(kr),dimension(:),allocatable::dopt_w
   real(kr),parameter::epsreg=1.e-3_kr
   ! ireg=2, legord>1 (DLA, IAEA, 8 Dec 2026): ncm34 = the joint matrix
   ! of the orders was replaced by its nearest correlation matrix; rg34
   ! = correlations of its (1,1) block (mt251 in covout)
   logical::ncm34=.false.
   real(kr),dimension(:,:),allocatable::rg34
   ! ireg=2 (DLA, IAEA, 8 Dec 2026): nearest correlation matrix (ncmcor)
   ! for at most njncm rows (larger: ireg=1), at most ncmit iterations,
   ! relative change tolerance ncmtol, eigenvalue floor etancm
   ! modified (DLA, IAEA, 9 Dec 2026): floor etancm=1e-3 (1e-3 times the
   ! mean eigenvalue of a correlation matrix; was epsreg*largest, which
   ! for large matrices, e.g. 3117 rows with largest 831, forced the
   ! eigenvalues up to 0.83: slow convergence and most correlation
   ! removed), tolerance 1e-4 (was 1e-6), at most 100 iterations (was
   ! 2000); not converged: the last iterate is shifted as in ireg=1
   integer,parameter::njncm=5000,ncmit=100
   real(kr),parameter::ncmtol=1.e-4_kr,etancm=1.e-3_kr
   integer::ipb34=0              ! 1: mean from the gendf mt251 (path B)
   real(kr)::q34=0
   real(kr),dimension(:,:),allocatable::cbm  ! mt51, cm: <U_1l(E) a_l>
   real(kr),dimension(:),allocatable::eleg,etab
   real(kr),dimension(:,:),allocatable::mleg,mtab
   real(kr),dimension(:),allocatable::amul,amulf
   real(kr),dimension(:),allocatable::wunion   ! int sigma_el*phi
   real(kr),dimension(:,:),allocatable::covsum
   ! added (DLA, IAEA, 1 Dec 2026): lab legendre moments of mt34 up to
   ! nlab34=legord (>1); output mf3 and mf34 under mtl34 (291 for mt2,
   ! 292 for mt51; mts not used by ENDF-6 nor by NJOY), with mf3/mf34
   ! under mto34 (251/254) kept as before (the (1,1) block).
   ! lmom34: number of mf4 moments in the frame of mf4 stored in
   ! mleg/mtab; rows lmom34+1..lmom34+nlab34 hold the lab moments.
   ! nlg34: legendre order (nl-1) of mf6/mt34 on the gendf tape (-1 none)
   integer::mtl34=291,nlab34=0,lmom34=0,nlg34=-1
   real(kr),dimension(:,:,:),allocatable::clab34 ! c(L,k,union group)
   real(kr),dimension(:,:),allocatable::mlab34   ! union lab moments
   real(kr),dimension(:,:,:),allocatable::covl34 ! union blocks (L,L1)
   real(kr),dimension(:),allocatable::w34        ! union weights
   real(kr),dimension(:,:),allocatable::amg34    ! group lab moments
   real(kr),dimension(:,:,:),allocatable::gbl34  ! group blocks (output)
   ! il0=1 (DLA, IAEA, 1 Dec 2026): union and group blocks (0,l),
   ! l=1..nlab34 (cov of the relative magnitude a_0 with a_l(lab));
   ! z00m34: largest |value| of the mf34 (0,0) blocks (null by the
   ! ENDF-6 convention, ENDF-102 section 34.3)
   real(kr),dimension(:,:,:),allocatable::covz34,gz34
   real(kr)::z00m34=0
   integer::nz034=0
   ! mf31 (DLA, IAEA, 1 Dec 2026): union-group fission cross section
   ! (weight sigma_f*phi of nu-bar) and flag for rdgout to return the
   ! sigma_f word of the nu-bar records
   real(kr),dimension(:),allocatable::sfu31
   integer::irdnf=0
   ! wsf31: union-group weight int sigma_f*phi of nu-bar: from the
   ! nu-bar records (flux*sigma_f), or from the pendf tape when a
   ! gendf tape is used (igd31=1) and npend is given: the gendf gives
   ! the group nu-bar, the pendf the weight inside the groups
   real(kr),dimension(:),allocatable::wsf31
   integer::igd31=0
   ! with gendf and pendf: int nu sigma_f phi of mt 452, 455, 456 and
   ! int sigma_f phi on the union grid (from mf1 and the pendf tape),
   ! computed before the mf31 sections are read (nuint repositions
   ! nendf)
   real(kr),dimension(:,:),allocatable::vnu31
   real(kr),dimension(:),allocatable::sfp31
   real(kr)::dreg34=0
   integer::nabs34=0

   integer::nmtres
   integer::mmtres(10)

   real(kr),dimension(:,:,:,:),allocatable::crr

   !--speed up options
   real(kr)::eskip1,eskip2,eskip3,eskip4

   !--control for sammy resonance processing
   !integer::isammy=0 ! sammy processing off
   integer::isammy=1 ! sammy processing on

contains

   subroutine errorr
   !--------------------------------------------------------------------
   !
   ! Produce cross section covariances from error files in ENDF format
   !
   ! First, the union energy grid of the users group structure
   ! and the ENDF covariance energies is determined.  The array
   ! of coefficients for derived cross sections is also constructed.
   ! Then multigroup cross sections are computed on the union
   ! grid (see grpav), or they are read from a multigroup cross
   ! section library and then collapsed to the union grid.  The
   ! methods of groupr are used for cross section averaging.  ENDF
   ! covariances and the group cross sections are then combined
   ! to get the basic covariance matrices (see covcal).  Finally,
   ! the basic matrices are combined to get covariances for
   ! derived reactions, the matrices are collapsed to the user's
   ! group structure, and the results are printed and/or written
   ! onto an output gendf tape for later use (see covout).
   !
   ! If resonance parameter covariances are present (MF32), they
   ! are processed and combined with the MF33 covariances.  This
   ! coding was taken from ERRORJ developed in Japan.
   !
   ! Covariances for angular distributions (MF34) and secondary
   ! energy distributions (MF35) can also be processed.
   !
   ! 9/17/2012 ... important changes
   ! - ngout = input gendf input tape
   !           - this tape may contain multiple temperatures,
   !             multiple Legendre moments and multiple sigma-0
   !             data, but ...
   !           - only the first (infinitely dilute) sigma-0
   !             data will be used.
   !
   ! - card 3 is now REQUIRED and the specified temperature must
   !   be one of those on the gendf tape.
   !   - default values are mprint=1, tempin=300
   !
   !---input specifications (free format)---------------------------
   !
   !  card 1
   !    nendf   unit for endf tape
   !    npend   unit for pendf tape
   !    ngout   unit for input group xsec (gendf) tape
   !            (if zero, group xsecs will be calculated)
   !            (if iread eq 2 or if mfcov eq 35 or 40 (see
   !             card 7), then ngout cannot be zero)
   !            (modified (DLA, IAEA, 1 Dec 2026): mfcov=31 also with
   !             ngout=0: nu-bar from mf1 and sigma_f from npend,
   !             weight sigma_f*phi; the gendf tape is used when it has
   !             all the mf31 mts (452, 455, 456).  Spontaneous fission
   !             (no energy dependence): nu-bar and sd printed only.)
   !            (if mfcov eq 35 (see card 7),
   !              ngout cannot be zero)
   !            (added DLA, IAEA, 7 Dec 2026: with mfcov=33 or 34
   !             (not iread=2), if npend and ngout are both given the
   !             union-group values have the pendf shape within each
   !             gendf group, normalized to the gendf group averages
   !             (the gendf averages are kept); with ngout only they are
   !             constant within each gendf group and the flux is
   !             proportional to the width, an approximation when the
   !             union grid (user groups plus the covariance energies
   !             of the evaluation) is finer than the gendf groups:
   !             a message is then given)
   !            (default=0)
   !    nout    unit for output covariance tape (default=0)
   !    nin     unit for input covariance tape (default=0)
   !            (nin and nout must be both coded or both binary)
   !    nstan   unit for ratio-to-standard tape (default=0)
   !
   !  card 2
   !    matd    material to be processed
   !    ign     neutron group option
   !            (ign definition same as groupr, except ign=-1,
   !            which means read in an energy grid, as in ign=1,
   !            and supplement this with the endf covariance grid
   !            within the range of the user-specified energies)
   !            (default=1)
   !    iwt     weight function option (default=6)
   !    iprint  print option (0/1=minimum/maximum) (default=1)
   !    irelco  covariance form (0/1=absolute/relative) (default=1)
   !
   !  card 3    (*** REQUIRED for njoy2012 and later ***)
   !    mprint  print option for group averaging (0/1=min (default)/max)
   !    tempin  temperature (default=300)
   !
   !---for endf/b version 4 (iverf=4) only--------------------------
   !
   !  card 4
   !    nek     number of derived xsec energy ranges
   !            (if zero, all xsecs are independent)
   !  card 5    (omit if nek=0)
   !    ek      nek+1 derived xsec energy bounds
   !  card 6    (omit if nek=0)
   !    akxy    derived cross section coefficients, one row/line
   !
   !---for endf/b version 5 or 6 (iverf=5 or 6) only------------------------
   !
   !  card 7
   !    iread   0/1/2=program calculated mts/input mts and eks/
   !            calculated mts plus extra mat1-mt1 pairs from input
   !            (default=0)
   !    mfcov   endf covariance file (31, 33, 34, 35 or 40) to be
   !            processed (default=33).
   !            note--contribution to group cross section
   !            covariances from resonance-parameter uncertainties
   !            (mf=32) is included when mfcov=33 is specified.
   !            (mf=-33) high speed calc for test case
   !            (mf=333) hight speed calc for test case (faster)
   !    irespr  processing for resonance parameter covariances
   !            (mf=32) (default=1)
   !            0 = area sensitivity method
   !            1 = 1% sensitivity method
   !    l       Legendre order for reaction MT (default=1)
   !            (if mfcov is not 34, legord is ignored)
   !            (modified (DLA, IAEA, 1 Dec 2026): for mfcov=34, l is
   !            the highest lab Legendre order of the output, all the
   !            blocks (l,l1) up to l are given (the lanl code wrote
   !            only the block (l,l1=ifissp)); default 1 = mu-bar, as
   !            lanl.  l1 is not used.  For l>1 the tape has, besides
   !            mf3/mt251 and mf34/mt251 (unchanged, the (1,1) block),
   !            mf3/mt291 (lab moments a_l, l=1..legord, one list per
   !            order; l=1 = mt251, l>=2 from mf4 weighted with
   !            sigma*phi) and mf34/mt291 (blocks (l,l1), l<=l1, of the
   !            lab moments, from all the mf34 orders, cm->lab with the
   !            exact U_lk); mt292 and mt254 for mt34=51.  mts 291 and
   !            292 are not used by ENDF-6 nor by NJOY.  legord is
   !            limited to the legendre order of mf6/mt34 when it is on
   !            the gendf tape.  Do not add mt251 to mt291 (the same
   !            (1,1) block).  irelco=0 advised (a_l can be ~0).)
   !            (modified (DLA, IAEA, 30 Nov 2026): for l=1 the output
   !            is the covariance of
   !            mt251, the elastic mu-bar in the laboratory system,
   !            obtained from all the mf34/mt2 sub-subsections l,l1>=1
   !            (cm: cov_lab = U cov_cm U^T; lab: (1,1) directly).
   !            ngout is optional for mfcov=34 (any mf4 ltt).)
   ! l1/ifissp  if mfcov is 34: Legendre order for reaction MT1 (default=1)
   !            if mfcov is 35: matrix to process (default=-1 which means process
   !            the subsection that includes efmean).  The value
   !            for ifissp that appears in njoy's standard output
   !            will equal the subsection containing efmean.
   !            (if mfcov is not 34 or 35, l1/ifissp is ignored)
   !    efmean  incident neutron energy (eV).  Process the covar-
   !            iance matrix subsection whose energy interval in-
   !            cludes efmean.  if ifissp=-1 and efmean is not
   !            specified, set efmean=2.e6_kr.  But if there is only
   !            one subsection, process it and if the input efmean
   !            was not within this subsection's energy range then
   !            redefine efmean to equal the average energy for
   !            this subsection.
   !            (if mfcov is not 35, efmean is ignored)
   !    dap     user specified scattering radius uncertainty, given
   !            as a fraction (i.e., dap=0.1 means 10% uncertainty
   !            in the scattering radius).  The default value is
   !            zero.  This variable is only defined for mfcov=33
   !            and if non-zero will be used in lieu of any data
   !            that might have been read from the nendf tape.
   !    ireg    (added DLA, IAEA, 1 Dec 2026) regularization of
   !            invalid correlation matrices (8th entry of card 7):
   !            0 = none, warning only (default, lanl values)
   !            1 = eigenvalue shift of the joint correlation matrix
   !                R (rows with variance>0, at most 15000):
   !                R'=(R+delta*I)/(1+delta), delta=-lowest+epsreg*
   !                largest (epsreg=1e-3): variances unchanged, every
   !                correlation divided by 1+delta.
   !            2 = nearest correlation matrix (Higham): the
   !                correlation matrix nearest to R (Frobenius norm)
   !                with eigenvalues not below 1e-3 (the mean
   !                eigenvalue of a correlation matrix is 1) and the
   !                zero correlations of R kept (none is created);
   !                variances unchanged, the correlations change
   !                mostly where R is invalid (rows with variance>0,
   !                at most 5000; larger: ireg=1, message).  At most
   !                100 iterations (relative change below 1e-4);
   !                then, if eigenvalues below 1e-3 remain, the last
   !                iterate is shifted as in ireg=1 (zeros kept); not
   !                converged: warning, matrix to use with caution.
   !                Progress on the terminal every 25 iterations.
   !            Both: negative variances first taken in absolute
   !            value (listed) and correlations |r|>1 clipped to +-1;
   !            the output tape is rewritten.  Joint matrix: for
   !            mfcov=31, 33, 40 the independent reactions of the run
   !            (cross-reaction blocks included); the derived ones
   !            (sums of other reactions, e.g. mt1 and mt4) are
   !            rebuilt from the regularized independent ones and
   !            stay the sums of their parts.  For mfcov=34 the
   !            legendre orders l>=1 of the reaction (the (0,l)
   !            blocks of il0 are not changed).  Not done for
   !            mfcov=35 (zero-sum rule) nor for the intermediate
   !            tape of mfcov=33 with il0=2.  The result is a valid
   !            matrix, not a corrected evaluation.
   !            modified (DLA, IAEA, 8 Dec 2026): ireg=1 was the
   !            shift of each reaction alone (diagonal blocks), which
   !            left the joint matrix invalid and the derived
   !            reactions no longer the sums of their parts; ireg=2
   !            (7 Dec 2026) was the joint shift, now ireg=1.
   !            Whatever ireg, the correlations |r|>1 of every pair
   !            of reactions (user groups) are listed (before, only
   !            the diagonal blocks were checked) (DLA, IAEA, 7 Dec
   !            2026).
   !    mt34    (mfcov=34 only; added DLA, IAEA, 1 Dec 2026) mf34
   !            reaction: 2 = elastic, output mt251 (default, lanl);
   !            51 = first inelastic level, output mt254 (lab mu-bar
   !            of mt51, sigma_51*phi weighted; mt254 is not used by
   !            ENDF-6 nor by NJOY).  It is the 9th entry of card 7
   !            (e.g. 0 34 1 1 1 0 0 0 51/)
   !    il0     (mfcov=34 only; added DLA, IAEA, 1 Dec 2026) cross
   !            section - angle correlation from the mf34 l=0 blocks
   !            (ENDF-102 34.1-34.3: the magnitude-shape covariances
   !            are given with a_0; the (0,0) blocks are null, the
   !            cross section covariances being in mf33).  10th entry
   !            of card 7.
   !            0 = not processed (default, lanl)
   !            1 = the (0,l) blocks, l=1..legord, cov(a_0,a_l(lab)),
   !                written in mf34/mt291 (mt292) before the (l,l1)
   !                blocks; cm->lab: sum_k U_lk cov(a_0,a_k), k>=1
   !                (the magnitude does not depend on the frame)
   !            2 = covariance of sigma*a_l (l=0..legord, the
   !                legendre components of the differential cross
   !                section) under mt295 (mt2) or mt296 (mt51), in mf3
   !                and mf34 after mt291/292 (DLA, IAEA, 3 Dec 2026):
   !                  d(sigma a_l) = sigma (a_l x + d a_l), x = dsigma/sigma,
   !                with cov(x,x) from mf33 (and mf32), cov(x,a_l) from
   !                the (0,l) blocks and cov(a_l,a_l1) from the (l,l1)
   !                blocks, combined on the union grid and collapsed
   !                with phi weights.  Two errorr runs: first mfcov=33
   !                with il0=2 and the same mt34 (output groups = the
   !                user groups supplemented with the mf33 and mf34/mt34
   !                energies, as ign=-1; mf32 included), then mfcov=34
   !                with il0=2 and that tape on nin (not copied to
   !                nout).  A (0,l) block with mt1 /= mt34 (correlation
   !                with another reaction) is not processed (warning).
   !                mt291/292 then also have l=0: a_0=1 in mf3 and the
   !                block (0,0) = relative covariance of sigma (mf33 of
   !                nin, sigma*phi weights), as mt295/296 (absolute,
   !                combined).
   !
   !  following cards only if iread eq 1
   !  card 8
   !    nmt     no. mts to be processed
   !    nek     no. derived cross section energy ranges
   !            (if zero, all xsecs are independent)
   !  card 8a
   !    mts     nmt mts
   !  card 8b   (omit if nek=0)
   !    ek      nek+1 derived cross section energy bounds
   !  card 9    (omit if nek=0)
   !    akxy    derived cross section coefficients, one row/line
   !
   !  following card only if iread eq 2
   !  card 10
   !    mat1    cross-material reaction to be added to
   !    mt1         covariance reaction list.
   !            repeat for all mat1-mt1 pairs desired
   !            terminate with mat1=0.
   !
   !  following card only if nstan ne 0
   !  card 11
   !    matb    standards reaction referenced
   !    mtb         in matd.
   !    matc    standards reaction to be
   !    mtc         used instead.
   !            repeat for all standard reactions to be redefined.
   !            terminate with matb=0.
   !  note.  if matb(1) and mtb(1) are negative, then matc(1) and
   !    mtc(1) identify a third reaction, correlated with matd thru
   !    the use of the same standard.  covariances of all reactions
   !    in matd (which reference the standard) with the reaction
   !    matc(1)-mtc(1) will be produced.  the standard reaction
   !    must be identified on card 10 and repeated as the negative
   !    entries on card 11.  the group xsec tape ngout must include
   !    all covariance reactions in matd, plus matc(1)-mtc(1).
   !
   !  card 12a (for ign eq 1 or ign eq -1)
   !    ngn     number of groups
   !  card 12b
   !    egn     ngn+1 group bounds (ev)
   !  card 13 (for iwt eq 1 only)
   !    wght    weight function as a tab1 record
   !  card 13b  analytic flux parameters (iwt=4 only)
   !    eb      thermal break (ev)
   !    tb      thermal temperature (ev)
   !    ec      fission break (ev)
   !    tc      fission temperature (ev)
   !
   ! ---options for input variables------------------------------------
   !
   !      ign          meaning
   !      ---          -------
   !       1           arbitrary structure (read in)
   !      -1           arbitrary structure (read in), supplemented with endf
   !                   covariance grid
   !       2           csewg 239-group structure
   !       3           lanl 30-group structure
   !       4           anl 27-group structure
   !       5           rrd 50-group structure
   !       6           gam-i 68-group structure
   !       7           gam-ii 100-group structure
   !       8           laser-thermos 35-group structure
   !       9           epri-cpm 69-group structure
   !      10           lanl 187-group structure
   !      11           lanl 70-group structure
   !      12           sand-ii 620-group structure
   !      13           lanl 80-group structure
   !      14           eurlib 100-group structure
   !      15           sand-iia 640-group structure
   !      16           vitamin-e 174-group structure
   !      17           vitamin-j 175-group structure
   !      18           xmas nea-lanl
   !      19           ecco  33-group structure
   !      20           ecco 1968-group structure
   !      21           tripoli 315-group structure
   !      22           xmas lwpc 172-group structure
   !      23           vit-j lwpc 175-group structure
   !      24           shem cea 281-group structure
   !      25           shem epm 295-group structure
   !      26           shem cea/epm 361-group structure
   !      27           shem epm 315-group structure
   !      28           rahab aecl 89-group structure
   !      29           ccfe   660-group structure  (30 MeV)
   !      30           ukaea 1025-group structure  (30 MeV)
   !      31           ukaea 1067-group structure (200 MeV)
   !      32           ukaea 1102-group structure   (1 GeV)
   !      33           ukaea  142-group structure (200 MeV)
   !      34           lanl 618-group structure
   !
   !      iwt          meaning
   !      ---          -------
   !       1           read in smooth weight function
   !       2           constant
   !       3           1/e
   !       4           1/e + fission spectrum + thermal maxwellian
   !       5           epri-cell lwr
   !       6           (thermal) -- (1/e) -- (fission + fusion)
   !       7           same with t-dep thermal part
   !       8           thermal--1/e--fast reactor--fission + fusion
   !       9           claw weight function
   !      10           claw with t-dependent thermal part
   !      11           vitamin-e weight function (ornl-5505)
   !      12           vit-e with t-dep thermal part
   !
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides timer,openz,error,repoz,closz,sigfig
   use endf ! provides endf routines and variables
   use samm ! provides s2sammy
   use physics ! provides amassn, amu, ev, hbar
   ! internals
   integer::i,icov,nb,nw,mprint,nwi,nx,ndictm,nwl,ix,l
   integer::mf,mt,neki,j,k,ii1,ii2,ii3,ii4
   integer::lim,ii,ntape,nek1,idone,iadd,nwscr
   integer::ng,ngp,iwtt,iw,np,nr
   integer::mat,nfissp,is
   integer::idum,isf31
   integer::iaddmt(5)
   real(kr)::dmy,time
   character(60)::strng
   integer::ios3            ! (DLA, IAEA, 2 Dec 2026)
   character(200)::card3
   real(kr)::b(17),z(10)
   character(4)::id(17)
   real(kr)::rd(17)
   equivalence(id(1),rd(1))
   real(kr),dimension(:),allocatable::dict
   real(kr),dimension(:),allocatable::temp
   real(kr),dimension(:),allocatable::scr
   integer,parameter::maxa=50000
   real(kr),dimension(:),allocatable::a
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::elo=1.e-5_kr
   real(kr),parameter::zero=0
   logical::need1,need2

   !--set samrml options
   Want_Partial_Derivs=.true.
   Want_Angular_Dist=.false.
   Want_SAMRML_BW=.false.
   Want_SAMRML_RM=.false.

   cwaven=sqrt(2*amassn*amu*ev)*1.e-12_kr/hbar

   !--read user input and write header.
   imode=-1
   iread=0
   mfcov=33
   iwt=0
   nas=0
   eclo=1.0e-5_kr
   echi=2.0e7_kr
   efmean=2.0e6_kr
   mffis=0
   igflag=0
   ncove=0
   ncovl=0
   call timer(time)
   write(nsyso,'(/&
     &'' errorr...produce cross section covariances'',&
     &26x,f8.1,''s'')') time
   write(nsyse,'(/'' errorr...'',59x,f8.1,''s'')') time
   ngout=0
   nout=0
   nin=0
   nstan=0
   nscr5=0
   read(nsysi,*) nendf,npend,ngout,nout,nin,nstan
   ngoutu=ngout

   if (nendf.eq.999) then
      read(nsysi,*) nitape,notape
      iadd=0
 1000 continue
      read(nsysi,*) ii
      if (ii.ne.0) then
         iadd=iadd+1
         if (iadd.gt.5) then
            call error('errorr','errorr in 999 option',' ')
         endif
         iaddmt(iadd)=ii
         goto 1000
      else
         call covadd(iadd,iaddmt,5,nitape,notape)
         call closz(nitape)
         call closz(notape)
         return
      endif
      call error('errorr','errorr in 999 option',' ')
   endif

   if (nendf.eq.nstan)&
      call error('errorr','nstan should be different from nendf','')

   call openz(nendf,0)
   call openz(npend,0)
   call openz(ngout,0)
   call openz(nout,1)
   call openz(nin,0)
   call openz(nstan,0)
   call repoz(nendf)
   call tpidio(nendf,0,0,b,nb,nw)
   call contio(nendf,0,0,b,nb,nw)
   call contio(nendf,0,0,b,nb,nw)
   emaxx=2.0e7_kr
   if (n1h.ne.0.and.n2h.eq.0) then
      iverf=4
      emaxx=1.5e7_kr
   else if (n2h.eq.0) then
      iverf=5
   else
      iverf=6
      call contio(nendf,0,0,b,nb,nw)
      if (c2h.gt.zero) emaxx=c2h
   endif
   nmt=0
   nmt1=0
   ign=1
   iwt=6
   iprint=1
   irelco=1
   mwtf=0
   read(nsysi,*) matd,ign,iwt,iprint,irelco
   if (iwt.le.0) then
      call mess ('errorj','input weighting function not supported',&
                 'switching to default, iwt=6')
      iwt=6
   endif
   if (ign.eq.19) then
      call mess ('errorr','neutron group structure option 19 has been ',&
                 'changed, you may want to use -1 instead')
      iwt=6
   endif
   mprint=0
   tempin=300
   ndop=0
   npg=0
   ! (DLA, IAEA, 2 Dec 2026) card 3 read from its own line, so that the
   ! optional entries ndop, npg do not take the next card when card 3
   ! has no '/' (e.g. LANL tests 27, 34, 47: "0 293.6")
   read(nsysi,'(a)') card3
   i=index(card3,'/')
   if (i.gt.0) card3(i:)=' '
   read(card3,*,iostat=ios3) mprint,tempin,ndop,npg ! ***Card 3 ... now required***
   if (ios3.gt.0) call error('errorr','card 3 not readable:',card3(1:60))
   ! (DLA, IAEA, 2 Dec 2026) ndop, npg
   if (ndop.lt.0) then
      ndop=6
      npg=20
   else if (ndop.gt.0) then
      if (npg.le.0) npg=20
   endif
   if (ndop.gt.0) then
      if (npg.gt.100) then
         call mess('errorr','npg > 100, 100 used',' ')
         npg=100
      endif
      if (ndop.lt.4) call mess('errorr',&
        'ndop < 4: doppler kernel truncated (+-3 widths: ~1e-4)',' ')
      if (npg.lt.5) call mess('errorr','npg < 5 points per group',' ')
      if (tempin.le.0.) then
         call mess('errorr','ndop>0 with tempin=0: nothing to broaden,',&
           '0 K sensitivities used (ndop=0)')
         ndop=0
      endif
   endif
   allocate(eni(nenimx))
   write(nsyso,'(/&
     &'' unit for endf tape ................... '',i10/&
     &'' unit for pendf tape .................. '',i10/&
     &'' unit for input gendf tape ............ '',i10/&
     &'' unit for output covariance tape ...... '',i10/&
     &'' unit for input covariance tape ....... '',i10/&
     &'' unit for ratio-to-standard tape ...... '',i10)')&
     nendf,npend,ngoutu,nout,nin,nstan
   write(nsyso,'(&
     &'' material to be processed ............. '',i10/&
     &'' neutron group option ................. '',i10/&
     &'' weight function option ............... '',i10/&
     &'' print option (0 min, 1 max) .......... '',i10/&
     &'' rel. cov. option (0 abs, 1 rel) ...... '',i10)')&
     matd,ign,iwt,iprint,irelco
   write(nsyso,'(&
     &'' group av. print option (0 min, 1 max)  '',i10)') mprint
   if (tempin.eq.0.) write(nsyso,'(&
     &'' temperature .......................... '',6x,''zero'')')
   if (tempin.ne.0.) write(nsyso,'(&
     &'' temperature .......................... '',f10.1)') tempin
   ! (DLA, IAEA, 2 Dec 2026)
   if (ndop.eq.0) write(nsyso,'(&
     &'' mf32 doppler option ndop ............. '',i10,&
     &'' (0 K sensitivities, default)'')') ndop
   if (ndop.gt.0) write(nsyso,'(&
     &'' mf32 doppler option ndop ............. '',i10/&
     &'' mf32 min. points per group npg ....... '',i10)') ndop,npg
   if (iverf.ne.4) then
      iread=0
      mfcov=33
      irespr=1
      legord=1
      ifissp=-1000
      isru=0
      dap=0
      mt34=2
      ireg=0
      il0=0
      ! (DLA, IAEA, 1 Dec 2026) optional entries 8-10: ireg, mt34, il0
      ! (defaults: lanl behaviour)
      read(nsysi,*) iread,mfcov,irespr,legord,ifissp,efmean,dap,&
        ireg,mt34,il0
      if (ireg.lt.0.or.ireg.gt.2) then
         write(strng,'(''illegal ireg='',i3)') ireg
         call error('errorr',strng,'(0, 1 or 2)')
      endif
      if (mfcov.eq.35.and.ireg.ne.0) then
         ireg=0
         call mess('errorr','ireg ignored for mfcov=35: the zero-sum'//&
           ' rule of mf35',&
           'would be broken by the regularization (warnings only)')
      endif
      ! modified (DLA, IAEA, 8 Dec 2026): ireg=1 and 2 act on the joint
      ! matrix for every mfcov (mfcov=34: the legendre orders l>=1 of
      ! the reaction); the fine union tape of mfcov=33 with il0=2 is an
      ! intermediate tape, regularized in the mfcov=34 run
      if (mfcov.eq.33.and.il0.eq.2.and.ireg.ne.0) then
         ireg=0
         call mess('errorr','ireg ignored for mfcov=33 with il0=2:',&
           'intermediate tape (fine union grid)')
      endif
      if (mfcov.eq.34.and.(il0.lt.0.or.il0.gt.2)) then
         write(strng,'(''illegal il0='',i3)') il0
         call error('errorr',strng,'(0, 1 or 2)')
      endif
      ! il0=2 (DLA, IAEA, 3 Dec 2026): mfcov=33 writes the fine union
      ! grid tape (mf33 of mt34 on U) for a later mfcov=34 run with
      ! il0=2, which reads it on nin
      if (mfcov.eq.33.and.il0.ne.0.and.il0.ne.2) then
         write(strng,'(''illegal il0='',i3,'' for mfcov=33'')') il0
         call error('errorr',strng,'(0, or 2: fine grid for mfcov=34)')
      endif
      if (mfcov.ne.33.and.mfcov.ne.34) il0=0
      if (mfcov.eq.33.and.il0.eq.2) then
         if (mt34.ne.2.and.mt34.ne.51) then
            write(strng,'(''mt34='',i4,'' not coded for il0=2'')') mt34
            call error('errorr',strng,'(2 or 51)')
         endif
         if (npend.eq.0.or.ngout.ne.0) call error('errorr',&
           'mfcov=33 with il0=2 needs npend',&
           '(cross sections on the fine grid; ngout=0)')
         if (nin.ne.0) call error('errorr','mfcov=33 with il0=2:',&
           'nin not allowed (the tape is used by mfcov=34)')
      endif
      if (mfcov.eq.34.and.il0.eq.2) then
         if (nin.eq.0) call error('errorr','il0=2 needs on nin the errorr'//&
           ' tape',' of a mfcov=33 run with il0=2')
         ! the union-group sigma and weights must be those of the fine
         ! grid U of nin: pendf averages, as in the mfcov=33 run
         ! (DLA, IAEA, 3 Dec 2026)
         if (npend.eq.0.or.ngout.ne.0) call error('errorr',&
           'mfcov=34 with il0=2 needs npend',&
           '(ngout=0, as the mfcov=33 run with il0=2)')
         mts34=295
         if (mt34.eq.51) mts34=296
      endif
      ! added (DLA, IAEA, 1 Dec 2026): mt34 = mf34 reaction (2 default,
      ! lanl; 51 = first inelastic level, output as mt254)
      if (mfcov.eq.34) then
         if (mt34.eq.2) then
            mto34=251
         else if (mt34.eq.51) then
            mto34=254
         else
            write(strng,'(''mt34='',i4,'' not coded for mfcov=34'')') mt34
            call error('errorr',strng,'(2 or 51)')
         endif
      endif
      if (mfcov.eq.35.and.ifissp.eq.-1000) ifissp=-1
      if (mfcov.eq.34.and.ifissp.eq.-1000) ifissp=1

      !--only allow legord=1 at this time
      if (mfcov.eq.34.and.legord.lt.0) then
         write(strng,'(''Legendre order l for mf34 cannot be less than zero'')')
         call error('errorr',strng,' ')
      endif
      if (mfcov.eq.34.and.ifissp.lt.0) then
         write(strng,'(''Legendre order l1 for mf34 cannot be less than zero'')')
         call error('errorr',strng,' ')
      endif
      ! modified (DLA, IAEA, 30 Nov 2026): the mf34 output is the lab
      ! covariance of mt251 (mu-bar, l=l1=1); other orders are not
      ! processed (the lanl code wrote them as mt251 relative to the
      ! lab mu-bar, which is not meaningful).
      ! (DLA, IAEA, 1 Dec 2026) legord = highest lab order of the
      ! output (all blocks l,l1<=legord); l1 (ifissp) is not used
      if (mfcov.eq.34.and.(legord.lt.1.or.legord.gt.lmxp)) then
         write(strng,'(''legord='',i3,'' for mfcov=34'')') legord
         call error('errorr',strng,'(1 to 32)')
      endif
      ! legord>1: lab moments l=1..legord under mt291 (mt2) or mt292
      ! (mt51), in addition to mt251/mt254 (DLA, IAEA, 1 Dec 2026)
      nlab34=0
      if (mfcov.eq.34.and.(legord.gt.1.or.il0.ge.1)) then
         ! il0>=1: mt291/mt292 also with legord=1 (DLA, IAEA, 1 Dec 2026)
         nlab34=legord
         mtl34=291
         if (mt34.eq.51) mtl34=292
      endif
      if (mfcov.eq.34.and.ifissp.ne.1) then
         write(strng,'(''l1='',i3,'' not used for mfcov=34;'')') ifissp
         call mess('errorr',strng,'all blocks (l,l1) up to l=legord are given')
         ifissp=1
      endif

      !--input check for legal and/or consistent options
      if (iread.lt.0.or.iread.gt.2) then
         write(strng,'(''illegal iread='',i3)') iread
         call error('errorr',strng,' ')
      endif
      ! npend and ngout given (DLA, IAEA, 7 Dec 2026): mfcov=33, 34
      ! (not iread=2: grpav is for one material) use the pendf shape
      ! within each gendf group, normalized to the gendf averages
      lpgnd=(npend.ne.0.and.ngout.ne.0.and.iread.ne.2.and.&
        (mfcov.eq.33.or.mfcov.eq.34))

      if (mfcov.eq.33.and.dap.ne.0) isru=1

      ! mfcov=31 also without gendf tape: nu-bar from mf1 and sigma_f
      ! from the pendf tape (DLA, IAEA, 1 Dec 2026)
      ! spontaneous fission (no energy dependence): nu-bar and its
      ! standard deviation printed, no multigroup output (sf31)
      isf31=0
      if (mfcov.eq.31) call sf31(isf31)
      if (mfcov.eq.31.and.isf31.eq.0.and.ngout.eq.0.and.npend.eq.0)&
        call error('errorr',&
        'mfcov=31 needs ngout (groupr mt452/455/456) or npend',' ')
      if ((mfcov.eq.35.or.mfcov.eq.40).and.ngout.eq.0)&
      then
         write(strng,'('' ngout must be nonzero when mfcov ='',i2)')&
               mfcov
         call error('errorr',strng,' ')
      endif

      !--for mf35 processing, check for spectrum data on the
      !--gendf tape, check for covariance matrix data on
      !--the endf tape and make a copy of this mat on nendf2.
      if (mfcov.eq.35) then
         call ngchk
         ngout=nscr5  !make ngout point to condensed gendf tape
         nwscr=500000
         allocate(scr(nwscr))
         ! check for spectrum in the gendf input file
         mat=0
         mf=0
         do while (mffis.le.6.and.mf.lt.7.and.mat.ne.-1)
            if (ngout.gt.0) then
               read(ngout,'(66x,i4,i2,i3)') mat,mf,mt
            else
               read(-ngout) mat,mf,mt
            endif
            if ((mf.eq.5.or.mf.eq.6).and.mt.eq.18) then
               mffis=mf
            endif
         enddo
         call repoz(ngout)
         if (mffis.eq.0) then
            strng='mfcov=35 requested but no spectra present'
            call error('errorr',strng,' ')
         else if(mffis.le.5) then
           strng='mf35 processing with the mf5 spectrum vector'
           call mess('errorr',strng,' ')
         else
           strng='mf35 processing with the mf6 spectrum matrix'
           call mess('errorr',strng,' ')
         endif
         ! check for the presence of spectrum covariances and for
         ! legal ifissp and/or efmean input.  if ifissp>0, set
         ! efmean=average for this interval; if ifissp=-1,
         ! redefine ifissp to whatever interval includes efmean.
         call findf(matd,35,18,nendf)
         call contio(nendf,0,0,scr,nb,nw)
         nfissp=n1h
         if (ifissp.gt.nfissp) then
            write(strng,'(''User ifissp ('',i2,'') not found.  Max on '',&
               & ''file is '',i2,''.'')') ifissp,nfissp
            call error('errorr',strng,' ')
         endif
         i=0
         idone=0
         do while (i.lt.nfissp)
            i=i+1
            call listio(nendf,0,0,scr,nb,nw)
            if (idone.eq.0) then
               eclo=c1h
               echi=c2h
            endif
            if (n1h.gt.ncovl) ncovl=n1h+6
            is=1
            do while (nb.ne.0)
               is=is+nw
               if (is.gt.nwscr) call error('errorj','storage exceeded.',' ')
               call moreio(nendf,0,0,scr(is),nb,nw)
            enddo
            if (i.eq.ifissp) then
               efmean=(eclo+echi)/2
               idone=1
            else if (ifissp.le.0) then
               if (eclo.le.efmean .and. echi.ge.efmean) then
                  ifissp=i
                  igflag=1
                  idone=1
               endif
               if (nfissp.eq.1) then
                  if (efmean.lt.eclo.or.efmean.gt.echi) then
                     efmean=(eclo+echi)/2
                     ifissp=1
                     write(strng,'('' reset efmean to '',1pe11.4,&
                        & '' eV.'')')efmean
                     call mess('errorr','only one subsection',strng)
                  else
                     ifissp=1
                     igflag=1
                  endif
               endif
            endif
         enddo
         if (ifissp.le.0) call error('errorj',&
           'no covariance data found for user ifissp/efmean',' ')
         call repoz(nendf)
         ! copy matd from nendf to nendf2
         nendf2=19
         if (nendf.lt.0)nendf2=-nendf2
         call openz(nendf2,0)
         call tpidio(nendf,0,0,b,nb,nw)
         math=0
         mfh=0
         mth=0
         call tpidio(0,0,nendf2,b,nb,nw)
         math=0
         do while (math.le.matd)
            call contio(nendf,0,0,b,nb,nw)
            if (math.eq.matd) then
               call contio(0,0,nendf2,b,nb,nw)
               call tomend(nendf,0,nendf2,scr)
               call atend(0,nendf2)
               math=10000
            else
               call tomend(nendf,0,0,b)
            endif
         enddo
         if (math.ne.10000) call error('errorj',&
           'nendf-to-nendf2 copy for matd failed',' ')
         ! added (DLA, IAEA, 1 Dec 2026): when the endf fission spectrum
         ! is only in mf6/mt18 (no mf5/mt18, e.g. FENDL-3.2 U-235 and
         ! U-238), the gendf spectrum must be the groupr mf6 matrix made
         ! from mf6 (groupr card "8 18"): groupr mfd=5 and 6 need mf5.
         call repoz(nendf2)
         call tpidio(nendf2,0,0,scr,nb,nw)
         i=0
         do
            call contio(nendf2,0,0,scr,nb,nw)
            if (math.eq.-1.or.mfh.gt.5) exit
            if (math.le.0.or.mth.eq.0) cycle
            if (mfh.eq.5.and.mth.eq.18) then
               i=1
               exit
            endif
            call tosend(nendf2,0,0,scr)
         enddo
         call repoz(nendf2)
         if (i.eq.0.and.mffis.ne.6) call error('errorr',&
           'the endf mt18 spectrum is only in mf6 (no mf5):',&
           'run groupr with "8 18" (mf6 matrix) for mfcov=35')
         deallocate(scr)
         call repoz(nendf)
      endif

      !--high speed test options
      eskip1=1.00002e0_kr
      eskip2=1.0003e0_kr
      eskip3=1.005e0_kr
      eskip4=1.05e0_kr
      if (mfcov.eq.-33) then
         eskip1=1.0002e0_kr
         eskip2=1.0003e0_kr
         eskip3=1.005e0_kr
         mfcov=33
      endif
      if (mfcov.eq.333) then
         eskip1=1.002e0_kr
         eskip2=1.003e0_kr
         eskip3=1.005e0_kr
         mfcov=33
      endif

      write(nsyso,'(&
        &'' read option (0 calc, 1 read, 2 combo)  '',i10/&
        &'' endf covariance file to be processed . '',i10)')&
        iread,mfcov
      if (mfcov.eq.33) write(nsyso,&
        '('' irespr processing option for mf=33 ... '',i10)') irespr
      ! (DLA, IAEA, 3 Dec 2026)
      if (mfcov.eq.33.and.il0.eq.2) write(nsyso,&
        '('' fine grid for mfcov=34, il0 .......... '',i10/&
        &'' mf34 reaction mt34 ................... '',i10)') il0,mt34
      ! added (DLA, IAEA, 30 Nov 2026): the area sensitivity method
      ! (irespr=0, subroutine resprp) read NER from the wrong field of
      ! the ENDF-6 mf32 isotope record, so it processed no energy range
      ! and the mf32 contribution was silently zero; it is also limited
      ! to resolved slbw/mlbw with lcomp=0 and no unresolved range.  The
      ! 1% sensitivity method (irespr=1) is used instead, so that the
      ! mf32 contribution the user asks for is added.
      if (mfcov.eq.33.and.irespr.eq.0) then
         irespr=1
         call mess('errorr','irespr=0 (area sensitivity method) is not'//&
           ' available for ENDF-6 mf32;',&
           'irespr=1 (1% sensitivity, errorj/sammy) is used instead')
      endif
      if (isru.ne.0) write(nsyso,&
        '('' user dap for scat radius unc override '',f11.4)') dap
      ! (DLA, IAEA, 1 Dec 2026)
      write(nsyso,&
        '('' regularization option ireg ........... '',i10)') ireg
      if (mfcov.eq.34) then
        write(nsyso,&
        '('' legendre order l for mf=34 ........... '',i10)') legord
        write(nsyso,&
        '('' legendre order l1 for mf=34 .......... '',i10)') ifissp
        ! (DLA, IAEA, 1 Dec 2026) optional entries 9-10 of card 7
        write(nsyso,&
        '('' mf34 reaction mt34 (output mt) ....... '',i10,'' ('',i3,&
        &'')'')') mt34,mto34
        write(nsyso,&
        '('' xs-angle correlation il0 ............. '',i10)') il0
        if (il0.eq.2) write(nsyso,&
        '('' sigma*a_l output mt .................. '',i10)') mts34
        ! added (DLA, IAEA, 30 Nov 2026)
        write(nsyso,'(/&
          &'' mfcov=34: the output (mt251) is the covariance of the'',&
          &'' elastic mu-bar in the''/&
          &'' laboratory system, by any path. a cm mf34 is transformed'',&
          &'' with cov_lab = U cov_cm U^t''/&
          &'' (U_1l, all mf34 orders l,l1>=1 and cross terms); a lab'',&
          &'' mf34 is used directly.''/&
          &'' a_l and mu-bar are weighted with sigma_el*phi (as groupr'',&
          &'' mt251); tabulated mf4''/&
          &'' data are integrated over mu (no gendf tape needed). with'',&
          &'' a gendf tape the mean''/&
          &'' is the gendf mt251; the mf4 value is printed for'',&
          &'' comparison. see the mf34 summary below.'')')
        ! added (DLA, IAEA, 1 Dec 2026)
        write(nsyso,'(/&
          &'' mt34 (9th entry of card 7, default 2): reaction of mf34.''/&
          &''   2: elastic, output mt251 (lanl).''/&
          &''  51: first inelastic level, output mt254 (lab mu-bar of'',&
          &'' mt51, weighted with sigma_51*phi; mt254 is not used by''/&
          &''      ENDF-6 nor by NJOY); cm->lab with the two-body'',&
          &'' kinematics of the level (mass ratio''/&
          &''      a(E)=awr*sqrt(1+(awr+1)*qi/(awr*E))); the mean is'',&
          &'' always from mf4 (path A).''/&
          &'' the mt251 text below applies to mt254 with mt51 in'',&
          &'' place of the elastic.'')')
        ! added (DLA, IAEA, 1 Dec 2026)
        write(nsyso,'(/&
          &'' legord (4th entry of card 7, default 1): highest lab'',&
          &'' legendre order. legord>1: in''/&
          &'' addition mf3/mt291 (lab moments a_l, l=1..legord; l=1 ='',&
          &'' mt251, l>=2 from mf4''/&
          &'' weighted with sigma*phi) and mf34/mt291 (all the blocks'',&
          &'' (l,l1), l<=l1, joint''/&
          &'' covariance of the lab moments, cm->lab with the exact'',&
          &'' U_lk and all the mf34''/&
          &'' orders); mt292 for mt34=51. mt251/mt254 unchanged (=the'',&
          &'' (1,1) block, not to be''/&
          &'' added). limited to the order of mf6/mt34 on the gendf'',&
          &'' tape. irelco=0 advised.'')')
        ! added (DLA, IAEA, 1 Dec 2026)
        write(nsyso,'(/&
          &'' il0 (10th entry of card 7, default 0): l=0 blocks of mf34'',&
          &'' (magnitude-shape, ENDF-102''/&
          &'' 34.1-34.3; (0,0) null by convention, the cross section'',&
          &'' covariance is in mf33).''/&
          &'' 0: not processed (lanl). 1: blocks (0,l), cov(a_0,a_l(lab)),'',&
          &'' a_0 = relative magnitude,''/&
          &'' in mf34/mt291 before the (l,l1) blocks (not in the joint'',&
          &'' check, not regularized).''/&
          &'' 2: covariance of sigma*a_l, l=0..legord (mt295 for mt2,'',&
          &'' mt296 for mt51; mf3 and''/&
          &'' mf34): d(sigma a_l) = sigma (a_l dsigma/sigma + d a_l),'',&
          &'' combined on the union grid''/&
          &'' with the mf33 covariance of mt34 read on nin, written by'',&
          &'' a previous mfcov=33 run''/&
          &'' with il0=2 and the same mt34 and groups (fine grid U ='',&
          &'' user groups + mf33 + mf34''/&
          &'' energies, mf32 included); nin is not copied to nout. a'',&
          &'' (0,l) block with mt1 /= mt34''/&
          &'' is not processed (warning). mt291/292 then also have l=0'',&
          &'' (a_0=1 in mf3, the''/&
          &'' relative covariance of sigma as block (0,0)), with the'',&
          &'' structure of mt295/296.''/&
          &'' irelco=0 advised.'')')
      endif
      ! (DLA, IAEA, 3 Dec 2026)
      if (mfcov.eq.33.and.il0.eq.2) write(nsyso,'(/&
        &'' il0=2 (10th entry of card 7) with mfcov=33: the output'',&
        &'' groups are the user groups''/&
        &'' supplemented with the mf33 and mf34/mt34 energies (fine'',&
        &'' grid U, as ign=-1), for''/&
        &'' a later mfcov=34 run with il0=2 and this tape on nin'',&
        &'' (covariance of sigma*a_l).'')')
      if (mfcov.eq.35) then
         write(nsyso,&
           '('' igflag ............................... '',i10/&
           &'' ifissp ............................... '',i10/&
           &'' efmean ...............................'',1p,e11.4)')&
           igflag,ifissp,efmean
         write(nsyso,'('' covariance matrix energy range .......'',&
           &1p,e11.4,'' to'',e11.4,'' eV'')') eclo,echi
      endif

      if (mfcov.ne.31.and.mfcov.ne.33.and.mfcov.ne.34.and.&
          mfcov.ne.35.and.mfcov.ne.40) then
         write(strng,'(''not coded for mfcov='',i3)') mfcov
         call error('errorr',strng,' ')
      endif
      ! (DLA, IAEA, 1 Dec 2026) explanation of ireg
      ! modified (DLA, IAEA, 8 Dec 2026): ireg=1 joint shift, ireg=2
      ! nearest correlation matrix
      write(nsyso,'(/&
        &'' ireg (8th entry of card 7, default 0): the eigenvalues of'',&
        &'' the correlation matrices''/&
        &'' in the user groups (rows with variance>0; not the'',&
        &'' evaluated matrix) are printed;''/&
        &'' invalid if the lowest is below -epsreg*largest (epsreg='',&
        &1p,e8.1,'').  the correlations''/&
        &'' |r|>1 of every pair of reactions are listed whatever'',&
        &'' ireg.''/&
        &'' 0: warning only (lanl values).''/&
        &'' 1: joint matrix R shifted, R''''=(R+delta*I)/(1+delta),'',&
        &'' delta=-lowest+epsreg*largest:''/&
        &'' every correlation divided by 1+delta.''/&
        &'' 2: nearest correlation matrix to R (Higham) with'',&
        &'' eigenvalues >= 1e-3 and''/&
        &'' the zeros of R kept: the correlations change mostly'',&
        &'' where R is invalid (at most'',i6/&
        &'' rows, else ireg=1; at most 100 iterations, then the'',&
        &'' shift of ireg=1 on the last''/&
        &'' iterate if needed).''/&
        &'' 1 and 2: negative variances in absolute value, |r|>1'',&
        &'' clipped to +-1, variances''/&
        &'' unchanged.  joint matrix: mfcov=31, 33, 40 the'',&
        &'' independent reactions, the derived''/&
        &'' ones (mt1, mt4, ...) rebuilt from them; mfcov=34 the'',&
        &'' legendre orders l>=1.  not for''/&
        &'' mfcov=35.  the result is a valid matrix, not a corrected'',&
        &'' evaluation.'')') epsreg,njncm
      ! (DLA, IAEA, 2 Dec 2026) explanation of ndop, npg
      write(nsyso,'(/&
        &'' ndop, npg (3rd and 4th entries of card 3, default 0): mf32'',&
        &'' resonance-parameter''/&
        &'' sensitivities.  ndop=0: computed at 0 K; the relative'',&
        &'' covariance is the 0 K one''/&
        &'' (group sensitivities scaled by sig_g(tempin)/sig_g(tlow),'',&
        &'' message where they differ''/&
        &'' by more than 1 %).  ndop>0: doppler broadened to tempin'',&
        &'' with the free-gas kernel''/&
        &'' of broadr (adjoint: broadened group weights), kernel to'',&
        &'' +-ndop doppler widths,''/&
        &'' at least npg points per group (npg<=0: 20, at most 100);'',&
        &'' ndop<0: ndop=6, npg=20.''/&
        &'' the relative covariance is then the one at tempin.'')')
      write(nsyso,'(/'' using endf-'',i1,'' format'')') iverf
   endif

   !--read covariance reaction types from end/b dictionary
   !--and set file 32 flag
   nscr2=0
   nwi=40000
   allocate(dict(nwi))
   call repoz(nendf)
   call tpidio(nendf,0,0,dict,nb,nw)
   call findf(matd,1,451,nendf)
   call contio(nendf,0,0,dict,nb,nw)
   nx=nint(dict(6))
   if (iverf.gt.4) call contio(nendf,0,0,dict,nb,nw)
   if (iverf.gt.5) call contio(nendf,0,0,dict,nb,nw)
   call hdatio(nendf,0,0,dict,nb,nw)
   if (iverf.gt.4) nx=nint(dict(6))
   do i=1,17
      rd(i)=dict(i+6)
   enddo
   do while (nb.ne.0)
      call moreio(nendf,0,0,dict,nb,nw)
   enddo
   ndictm=6*nx
   if (ndictm.gt.nwi) call error('errorr',&
     'not enough space for endf dictionary',' ')
   nw=nx
   call dictio(nendf,0,0,dict,nb,nw)
   ! (DLA, IAEA, 2 Dec 2026) covariance sections from the tape, checked
   ! against the dictionary (tapdic)
   call tapdic(nx,dict,nwi)
   nmt=0
   mf32=0
   mf33=0
   nga=0
   nwi=200
   ! mfcov=31: list also with a gendf tape (chk31g) (DLA, IAEA, 1 Dec 2026)
   if (ngout.eq.0.or.mfcov.eq.34.or.mfcov.eq.31.or.lpgnd)&
     allocate(iga(nwi))
   nlump=0
   nwl=nlmt*2
   allocate(lump(nwl))
   icov=0
   do ix=1,nx
      l=6*ix-3
      mf=nint(dict(l))
      if (mf.eq.32) mf32=1
      if (mf.eq.33) mf33=1
      mt=nint(dict(l+1))

      !--check dictionary for required files
      if (mfcov.eq.30.and.(mf.ge.30 .and. mf.le.33)) icov=icov+1
      if (mfcov.eq.31.and.mf.eq.31) icov=icov+1
      if (mfcov.eq.33.and.(mf.eq.32.or.mf.eq.33)) icov=icov+1
      if (mfcov.eq.34.and.mf.eq.34) icov=icov+1
      if (mfcov.eq.35.and.mf.eq.35) icov=icov+1
      if (mfcov.eq.40.and.mf.eq.40) icov=icov+1
      if (mf.eq.mfcov) then
         if (mt.eq.850.or.(mt.gt.870.and.mt.lt.875).or.mt.gt.891) then
            write(strng,'(''ignoring unknown mt = '',i5)')mt
            call mess('errorr',strng,'')
            cycle
         endif
         if (mt.gt.850.and.mt.le.870) go to 121
         if (ngout.ne.0.and.mfcov.ne.34.and.mfcov.ne.31.and..not.lpgnd)&
           go to 125
         nga=nga+1
         if (nga.gt.nwi) call error('errorr','too many reactions for mf34.',' ')
         iga(nga)=mt
         go to 125
     121 continue
         nlump=nlump+1
         if (nlump.gt.nlmt)&
           call error('errorr','too many lumped reaction types',' ')
         lump(1+2*(nlump-1))=mt
         lump(1+2*(nlump-1)+1)=0
     125 continue
         if (iverf.le.4) then
            nmt=nmt+1
            if (nmt.gt.nmtmax)&
              call error('errorr','too many reaction types.',' ')
            nmt1=nmt
            mats(nmt)=0
            mts(nmt)=mt
         endif
      endif
   enddo
   call tofend(nendf,0,0,dict)
   deallocate(dict)
   nwl=nlump*2

   !--check MF2 for the use of the sammy method
   nmtres=0
   ! no mf2 for spontaneous fission (sf31) (DLA, IAEA, 1 Dec 2026)
   if (isammy.gt.0.and.isf31.eq.0) then
      allocate(a(maxa))
      call s2sammy(nendf,a,maxa,mmtres,nmtres)
      if (nmtres.gt.0) then
         do i=1,nmtres
            if (mmtres(i).eq.103) mmtres(i)=600
            if (mmtres(i).eq.104) mmtres(i)=650
            if (mmtres(i).eq.105) mmtres(i)=700
            if (mmtres(i).eq.106) mmtres(i)=750
            if (mmtres(i).eq.107) mmtres(i)=800
         enddo
      else
         call desammy
      endif
      call findf(matd,2,0,nendf)
      deallocate(a)
   endif

   if (iverf.gt.4) go to 200

   !--set up coefficients for derived cross sections
   !--for covariance data in the endf/b-iv format
   read(nsysi,*) neki
   if (neki.gt.nkmax) then
      write(strng,'(''only'',i3,'' ek energies allowed'')') nkmax
      call error('errorr',strng,' ')
   endif
   write(nsyso,'(&
     &'' no. of derived xsec energy ranges .... '',i10)') neki
   nek=neki
   if (neki.eq.0) nek=1
   allocate(akxy(nmt,nmt,nek))
   if (neki.eq.0) then
      ek(1)=small
      ek(2)=big
      do i=1,nmt
         do j=1,nmt
            akxy(j,i,1)=0
            if (i.eq.j) akxy(j,i,1)=1
         enddo
      enddo
   else
     nek1=nek+1
     read(nsysi,*) (ek(i),i=1,neki)
     do i=1,nek1
        ek(i)=sigfig(ek(i),ndig,0)
     enddo
     do i=1,nek
        do j=1,nmt
           nw=nmt
           do k=1,nw
              z(k)=0
           enddo
             read(nsysi,*) (z(k),k=1,nw)
           do k=1,nmt
              akxy(k,j,i)=z(k)
           enddo
        enddo
     enddo
   endif
   go to 280

   !--set up coefficients for derived cross sections
   !--for covariance data in the endf/b-v, vi, and vii formats
  200 continue
   if (iread.eq.1) then
      nek=0
      read(nsysi,*) nmt,nek
      if (nmt.gt.nmtmax)&
        call error('errorr','too many reaction types.',' ')
      nmt1=nmt
      neki=nek
      if (nek.eq.0) nek=1
      nek1=nek+1
      write(nsyso,'(&
        &'' no. of mts to be processed ........... '',i10)') nmt
      write(nsyso,'(&
        &'' no. of derived xsec energy ranges .... '',i10)') nek
      allocate(akxy(nmt,nmt,nek))
      nw=nmtmax
      allocate(temp(nw))
      read(nsysi,*) (temp(i),i=1,nmt)
      do i=1,nmt
         mats(i)=0
         mts(i)=nint(temp(i))
      enddo
      ek(1)=small
      ek(2)=big
      if (neki.eq.0) then
         do j=1,nmt
            do k=1,nmt
               akxy(k,j,1)=0
               if (j.eq.k) akxy(k,j,1)=1
            enddo
         enddo
      else
         read(nsysi,*) (ek(i),i=1,nek1)
         do i=1,nek1
            ek(i)=sigfig(ek(i),ndig,0)
         enddo
         do i=1,nek
            do j=1,nmt
               read(nsysi,*) (akxy(k,j,i),k=1,nmt)
            enddo
         enddo
      endif
      deallocate(temp)
   endif

   !--read additional user-supplied mat1-mt1 pairs
   if (iread.eq.2) then
      idone=0
      do while (idone.eq.0)
         ii1=0
         read(nsysi,*) ii1,ii2
         if (ii1.eq.0) idone=1
         if (idone.eq.0) then
            nmt1=nmt1+1
            mats(nmt1)=ii1
            mts(nmt1)=ii2
         endif
      enddo
   endif

   !--read input for redefining the standard
   if (nstan.ne.0) then
      idone=0
      do while (idone.eq.0)
         ii1=0
         read(nsysi,*) ii1,ii2,ii3,ii4
         if (ii1.eq.0) idone=1
         if (idone.eq.0) then
            nas=nas+1
            if (nas.gt.nasmax)&
              call error('errorr','too many standards redefined.',' ')
            matb(nas)=ii1
            mtb(nas)=ii2
            matc(nas)=ii3
            mtc(nas)=ii4
         endif
      enddo
   endif

   !--check if there are data on file to process
   ! (DLA, IAEA, 1 Dec 2026) spontaneous fission mf31: printed by sf31
   if (icov.eq.0.or.isf31.eq.1) then
      if (isf31.eq.1) then
         call mess('errorr','mf31 of spontaneous fission (no energy'//&
           ' dependence):','nu-bar and sd printed, no multigroup output')
      else
      write(strng,'(''no data on file for mfcov='',i3)') mfcov
      call mess('errorr',strng,'processing terminated')
      endif
      !--skip remaining errorr input (if any)
      if (abs(ign).eq.1) then
         read(nsysi,*) ng
         ngp=ng+1
         read(nsysi,*) (dmy,i=1,ngp)
      endif
      iwtt=iabs(iwt)
      if (iwtt.eq.1) then
         iw=1000
         allocate(wght(iw))
         read(nsysi,*)(wght(i),i=1,iw)
         nr=nint(wght(5))
         np=nint(wght(6))
         iw=6+2*nr+2*np
         deallocate(wght)
      else if (iwtt.eq.4) then
         read(nsysi,*) eb,tb,ec,tc
      endif
      go to 330
   endif

   !--if present, condense the input GENDF tape:
   !  - will only contain matd plus (if iread=2) the nmt1 list of
   !    materials from card 10 at tempin, infinitely dilute and p1.
   !  - if mfcov=35, we already did this.
   if (ngout.ne.0 .and. mfcov.ne.35) then
      nlg34=-1
      ngout0=ngout  ! original gendf tape, for rpx32t (DLA, IAEA, 1 Dec 2026)
      call ngchk
      ngout=nscr5  !make ngout point to condensed gendf tape
      ! (DLA, IAEA, 1 Dec 2026) legord>1: the lab orders are limited to
      ! the legendre order of the gendf mf6/mt34 scattering matrix, if
      ! it is on the tape (the order used by the transport calculation)
      if (nlab34.ge.1.and.nlg34.ge.0.and.nlg34.lt.nlab34) then
         write(strng,'(''legord='',i3,'' > gendf mf6/mt'',i2,&
           &'' order'',i3)') nlab34,mt34,nlg34
         nlab34=max(nlg34,1)
         if (nlab34.eq.1.and.il0.eq.0) nlab34=0
         call mess('errorr',strng,'lab orders limited to the gendf order')
      else if (nlab34.gt.1.and.nlg34.lt.0) then
         write(strng,'(''no mf6/mt'',i2,'' on the gendf tape:'')') mt34
         call mess('errorr',strng,&
           'lab orders up to legord, means of l>=2 from mf4')
      endif
   endif

   !--mt1 derived from the mf33 partials when missing (DLA, IAEA,
   !  30 Nov 2026)
   nc1=0
   nendf0=nendf
   if (mfcov.eq.33.and.iread.ne.1) call addmt1

   !--construct the union energy grid and akxy array
   call gridd(neki)
   ! il0=2 (DLA, IAEA, 3 Dec 2026): fine grid U (mfcov=33: mf34/mt34
   ! energies added; mfcov=34: U read on nin and added)
   if (mfcov.eq.33.and.il0.eq.2) call eni34(1)
   if (mfcov.eq.34.and.il0.ge.1) call eni34(0)
   if (mfcov.eq.34.and.il0.eq.2) call rdin34
   if (nlump.gt.0) call lumpmt
   if (nc1.gt.0) call expmt1  ! (DLA, IAEA, 1 Dec 2026)

   !--print the akxy array
  280 continue
   if (neki.ne.0) then
      write(nsyso,'(/'' coefficients for derived cross sections'')')
      lim=nmt
      if (nmt.gt.10) lim=10
      do i=1,nek
         write(nsyso,'(/'' for'',1p,e12.4,'' to '',e12.4,'' ev''/)')&
           ek(i),ek(i+1)
         write(nsyso,'(3x,''mt -'',10(4x,i3))') (mts(ii),ii=1,lim)
         if (nmt.gt.lim) write(nsyso,'(7x,10i7)') (mts(ii),ii=11,nmt)
         write(nsyso,'(''  --- -'',10(4x,a3))') ('---',ii=1,lim)
         do j=1,nmt
            write(nsyso,'(2x,i3,'' -'',10f7.1/(5x,'' -'',10f7.1))')&
              mts(j),(akxy(k,j,i),k=1,nmt)
         enddo
      enddo
   endif

   !--print out resonance method used
   if (mf33.eq.1.and.nmtres.gt.0) then
      write(nsyso,'(/'' using sammy resonance method'')')
   else if (mf33.eq.1) then
      write(nsyso,'(/'' using errorj resonance method'')')
   endif

   !--prepare a scratch tape for use by grpav or colaps & define
   !  the user multigroup array (egn(1:ngn+1))

   ntape=-10 !careful ... must match ngout (grpav) and ntp (colaps)!
   call openz(ntape,1)
   call egngpn(ign,ngn,egn)
   if (mfcov.eq.34.and.il0.eq.2) call chku34  ! (DLA, IAEA, 3 Dec 2026)

   !--if an mfcov=34 job, check various mf4 and mf34 flags to see
   !  whether a gendf tape is required.
   ! modified (DLA, IAEA, 30 Nov 2026): the mf4 data are processed for
   ! any ltt (tabulated distributions are integrated over mu), so a
   ! gendf tape is no longer required. resolve the mf34 frame
   ! (lct=0: as mf4) and the legendre orders used for mt251.
   if (mfcov.eq.34) then
      need1=.false.           !Assumed default, no input gendf tape
      need2=.false.           !gendf tape no longer required
      if (ngout.ne.0) need1=.true. !User has supplied a gendf tape
      if (lct11.lt.0) call error('errorr',&
        'no mf34 sub-subsection for l=l1=1 of mt34',' ')
      lfr34=lct11
      if (lfr34.eq.0) lfr34=lct4
      if (lfr34.ne.1) lfr34=2
      if (lfr34.eq.1) then
         lmx34=1
         ! legord>1: lab blocks up to legord (DLA, IAEA, 1 Dec 2026)
         if (nlab34.gt.1) lmx34=min(nl34,nlab34)
         if (nlab34.gt.nl34) then
            write(strng,'(''lab mf34/mt'',i2.2,'' has orders up to'',i3)')&
              mt34,nl34
            call mess('errorr',strng,&
              'the lab blocks with higher l are zero (no data)')
         endif
      else
         lmx34=min(nl34,lmxp)
      endif
      ! (DLA, IAEA, 1 Dec 2026) warning for very high mf34 orders (above
      ! 20, the former limit): unusual for covariance data
      if (nl34.gt.20) then
         write(strng,'(''mf34/mt'',i2.2,'' gives legendre orders up to'',&
           &i3,'' (> 20)'')') mt34,nl34
         call mess('errorr',strng,'unusual orders for covariances, check')
      endif
   endif

   !--compute group constants on union grid, either from pointwise
   !  input (npend) or multigroup input (ngout).
   !  - net result is an ngout=-10 "gendf" tape with multigroup data
   !    collapsed to the union energy grid.
   ! mfcov=31 (DLA, IAEA, 1 Dec 2026): the gendf tape is used when it
   ! has all the nu-bar sections of mf31; otherwise nu-bar and sigma_f
   ! are computed from mf1 and the pendf tape (grpav)
   if (mfcov.eq.31.and.ngout.ne.0) then
      call chk31g(ngout,idum)
      if (idum.ne.0) then
         if (npend.eq.0) then
            write(strng,'(''mt'',i3,'' not on the gendf tape'')') idum
            call error('errorr',strng,'run groupr with it, or give npend')
         endif
         write(strng,'(''mt'',i3,'' not on the gendf tape:'')') idum
         call mess('errorr',strng,'nu-bar and sigma_f from mf1 and pendf')
         ngout=0
      endif
   endif
   igd31=0
   if (mfcov.eq.31.and.ngout.ne.0) igd31=1
   if (ngout.eq.0) then
      call grpav(mprint,tempin)
   else if (lpgnd) then
      ! (DLA, IAEA, 7 Dec 2026) pendf shapes, gendf group averages
      call grpcol(mprint)
   else
      call colaps
   endif

   !--if processing mf=34 data (mt2/mt251, or mu-bar only at the moment)
   !  then call grpav4 and create a gendf-like tape with a mf4, mt2
   !  header record followed by union grid multigroup mu-bar identified
   !  as mf3,mt2.
   if (mfcov.eq.34) then
      call grpav4(mprint)
   endif

   write(nsyso,'(/&
     &'' processing mat  '',i4/&
     &'' ---------------------''/&
     &1x,17a4)') matd,(id(i),i=1,17)
   write(nsyse,'(/&
     &'' processing mat  '',i4/&
     &'' ---------------------''/&
     &1x,17a4)') matd,(id(i),i=1,17)

   !--compute MF33 covariance matrices
   ek(1)=sigfig(ek(1),ndig,0)
   if (abs(egn(1)-elo).le.eps) egn(1)=elo
   call covcal

   !--add MF32 covariance matrices and write output tape.
   call covout

   !--errorr is finished.
   call atend(nout,0)
   ! joint check (and ireg=1, 2) of all the reactions (DLA, IAEA, 7 Dec 2026)
   if (mfcov.eq.31.or.mfcov.eq.40.or.(mfcov.eq.33.and.il0.ne.2))&
     call jntcov
  330 continue
   if (nmtres.ne.0) call desammy
   if (allocated(flx))  deallocate(flx)
   if (allocated(sig))  deallocate(sig)
   if (allocated(cov))  deallocate(cov)
   if (allocated(egn))  deallocate(egn)
   if (allocated(lump)) deallocate(lump)
   if (allocated(iga))  deallocate(iga)
   if (allocated(un))   deallocate(un)
   if (allocated(akxy)) deallocate(akxy)
   if (allocated(eni))  deallocate(eni)
   if (allocated(wght)) deallocate(wght)
   call repoz(nout)
   call repoz(nin)
   call repoz(nendf)
   call repoz(ngout)
   call repoz(npend)
   call repoz(nstan)
   call closz(nstan)
   call closz(nendf)
   if (nendf.ne.nendf0) nendf=nendf0  ! (DLA, IAEA, 30 Nov 2026)
   if (mfcov.eq.35) call closz(nendf2)
   call closz(npend)
   call closz(ngout)
   call closz(nin)
   call closz(nout)
   call timer(time)
   write(nsyso,'(69x,f8.1,''s''/1x,77(''*''))') time
   return
   end subroutine errorr

   subroutine tapdic(nx,dict,nwi)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): the covariance sections (mf 30-40)
   ! of material matd are taken from the tape, not from the mf1/mt451
   ! dictionary.  Before, a section on the tape but not in the
   ! dictionary was ignored (its group cross section not computed:
   ! sigma 0, covariance lost, only an rdgout message), and a dictionary
   ! entry without section gave wrong results.  Now: a section on the
   ! tape but not in the dictionary is used, with a warning; a
   ! dictionary entry (mf 30-40) without section on the tape is
   ! ignored, with a warning (both are violations of the ENDF-6 format
   ! to be reported to the evaluators).  The run stops later only if
   ! no covariance section is left for mfcov.  The dictionary entries
   ! of the other files are kept; the
   ! covariance entries are replaced by the sections of the tape, in
   ! the order of the tape.  On return nendf is at mf1/mt451 of matd.
   !--------------------------------------------------------------------
   use util ! provides repoz,error,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::nx,nwi
   real(kr)::dict(nwi)
   ! internals
   integer,parameter::mxs=5000
   integer::tmf(mxs),tmt(mxs),nt,i,j,nb,nw,nk,mf,mt,nwarn
   integer,dimension(:),allocatable::kmf,kmt
   logical::found
   real(kr),dimension(:),allocatable::b
   character(60)::strng1,strng2

   allocate(b(npage+50))
   !--sections of matd on the tape
   call repoz(nendf)
   call tpidio(nendf,0,0,b,nb,nw)
   call findf(matd,1,0,nendf)
   nt=0
   do
      call contio(nendf,0,0,b,nb,nw)
      if (math.ne.matd) exit
      if (mfh.eq.0.or.mth.eq.0) cycle
      if (mfh.ge.30.and.mfh.le.40) then
         nt=nt+1
         if (nt.gt.mxs) call error('tapdic','too many sections',' ')
         tmf(nt)=mfh
         tmt(nt)=mth
      endif
      call tosend(nendf,0,0,b)
   enddo

   !--dictionary entries without section: warning, ignored
   nwarn=0
   do i=1,nx
      mf=nint(dict(6*i-3))
      mt=nint(dict(6*i-2))
      if (mf.lt.30.or.mf.gt.40) cycle
      found=.false.
      do j=1,nt
         if (tmf(j).eq.mf.and.tmt(j).eq.mt) found=.true.
      enddo
      if (.not.found) then
         write(strng1,'(''mf'',i3,'' mt'',i4,'' is in the mf1 dictionary'')')&
           mf,mt
         nwarn=nwarn+1
         strng2='but not on the tape: ignored (evaluation issue)'
         call mess('tapdic',strng1,strng2)
      endif
   enddo

   !--sections not in the dictionary: warning, used
   do j=1,nt
      found=.false.
      do i=1,nx
         if (nint(dict(6*i-3)).eq.tmf(j).and.nint(dict(6*i-2)).eq.tmt(j))&
           found=.true.
      enddo
      if (.not.found) then
         nwarn=nwarn+1
         write(strng1,'(''mf'',i3,'' mt'',i4,'' on the tape is not in'')')&
           tmf(j),tmt(j)
         strng2='the mf1 dictionary: used (evaluation issue)'
         call mess('tapdic',strng1,strng2)
      endif
   enddo

   !--rebuild the list: other files from the dictionary, mf 30-40
   !  from the tape
   if (nwarn.gt.0) then
      allocate(kmf(nx+nt))
      allocate(kmt(nx+nt))
      nk=0
      do i=1,nx
         mf=nint(dict(6*i-3))
         if (mf.ge.30.and.mf.le.40) cycle
         nk=nk+1
         kmf(nk)=mf
         kmt(nk)=nint(dict(6*i-2))
      enddo
      do j=1,nt
         nk=nk+1
         kmf(nk)=tmf(j)
         kmt(nk)=tmt(j)
      enddo
      if (6*nk.gt.nwi) call error('tapdic','dictionary storage exceeded',' ')
      do i=1,nk
         dict(6*i-5)=0
         dict(6*i-4)=0
         dict(6*i-3)=kmf(i)
         dict(6*i-2)=kmt(i)
         dict(6*i-1)=0
         dict(6*i)=0
      enddo
      nx=nk
      deallocate(kmf)
      deallocate(kmt)
   endif

   !--back to mf1/mt451 of matd
   call repoz(nendf)
   call tpidio(nendf,0,0,b,nb,nw)
   call findf(matd,1,451,nendf)
   deallocate(b)
   return
   end subroutine tapdic

   subroutine addmt1
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 30 Nov 2026): when mf33 has no mt1 but has mt2,
   ! mt1 is added as a derived reaction (nc-type sub-subsection, lty=0,
   ! over the energy range of mf3/mt1) = the sum of the mf33 reactions
   ! that are partials of mt1, each one counted once (mt3 if present,
   ! else the partials; a sum, 4, 18, 103-107, replaces its components;
   ! a lumped reaction 851-870 replaces its components (MTL of their
   ! mf33 heads, no data of their own), unless they are inside a sum
   ! present; 27 and 101 are not used).  The reactions without
   ! mf33 enter with zero covariance, so mt1 is added only when the
   ! partials with mf33 give at least 99 % of sigma_1 at 0.0253 eV
   ! (pendf tape); otherwise, and without mt2 (dosimetry-type mf33, as in
   ! IRDFF-II), a message.  The mf32 contribution to mt1 is the one of an
   ! mt1 given in mf33.  The endf material is copied to a scratch tape
   ! (unit 18) with the mt1 section added before the first mf33 section.
   ! The coverage per group is printed by covmt1.  Before, errorr gave
   ! only the mts of mf33 (ENDF/B-VIII.1 Rh-103, Ru, Pd, Xe, Sm, Er, ...).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides openz,repoz,error,mess
   use endf ! provides endf routines and variables
   ! internals
   integer::nb,nw,i,j,nm,ip,ir,idis,newu,k,mts0,nr,np,ntt
   real(kr),dimension(:),allocatable::t
   integer::lst(nmtmax),mtl(999)
   logical::have(999),done,inl
   real(kr)::s1,sc,e1,e2,y,enext,cov
   real(kr),dimension(:),allocatable::b
   character(60)::strng
   real(kr),parameter::eth=0.0253e0_kr
   real(kr),parameter::cmin=0.99e0_kr

   allocate(b(max(npage+50,20000)))
   !--mts of mf33
   have=.false.
   mtl=0
   call repoz(nendf)
   call tpidio(nendf,0,0,b,nb,nw)
   call findf(matd,33,0,nendf)
   do
      call contio(nendf,0,0,b,nb,nw)
      if (mfh.ne.33) exit
      if (mth.gt.0.and.mth.lt.1000) then
         have(mth)=.true.
         mtl(mth)=l2h
      endif
      call tosend(nendf,0,0,b)
   enddo
   if (have(1)) then
      deallocate(b)
      return
   endif
   if (.not.have(2)) then
      call mess('addmt1','no mt1 and no mt2 in mf33:',&
        'mt1 not derived (dosimetry-type mf33)')
      deallocate(b)
      return
   endif
   if (npend.eq.0) then
      call mess('addmt1','no mt1 in mf33: no pendf tape',&
        'to check the coverage, mt1 not derived')
      deallocate(b)
      return
   endif

   !--partials of mt1, each one counted once
   nm=0
   if (have(3)) then
      nm=2
      lst(1)=2
      lst(2)=3
   else
      do i=2,999
         if (.not.have(i)) cycle
         if (i.eq.3.or.i.eq.27.or.i.eq.101) cycle
         if (mtl(i).ne.0) cycle  ! component of a lumped reaction
         if (i.ge.851.and.i.le.870) then
            ! lump: not used if its components are inside a sum present
            inl=.false.
            do j=1,999
               if (mtl(j).ne.i) cycle
               if (j.ge.50.and.j.le.91.and.have(4)) inl=.true.
               if ((j.eq.19.or.j.eq.20.or.j.eq.21.or.j.eq.38).and.&
                 have(18)) inl=.true.
               if (j.ge.600.and.j.le.649.and.have(103)) inl=.true.
               if (j.ge.650.and.j.le.699.and.have(104)) inl=.true.
               if (j.ge.700.and.j.le.749.and.have(105)) inl=.true.
               if (j.ge.750.and.j.le.799.and.have(106)) inl=.true.
               if (j.ge.800.and.j.le.849.and.have(107)) inl=.true.
            enddo
            if (inl) cycle
            nm=nm+1
            lst(nm)=i
            cycle
         endif
         if (i.ge.50.and.i.le.91.and.have(4)) cycle
         if ((i.eq.19.or.i.eq.20.or.i.eq.21.or.i.eq.38).and.have(18)) cycle
         if (i.ge.600.and.i.le.649.and.have(103)) cycle
         if (i.ge.650.and.i.le.699.and.have(104)) cycle
         if (i.ge.700.and.i.le.749.and.have(105)) cycle
         if (i.ge.750.and.i.le.799.and.have(106)) cycle
         if (i.ge.800.and.i.le.849.and.have(107)) cycle
         if (i.gt.200.and.i.lt.600) cycle
         nm=nm+1
         lst(nm)=i
      enddo
   endif

   !--coverage at 0.0253 eV from the pendf tape
   call rdtab1(npend,matd,1,t,ntt)
   nr=nint(t(5))
   np=nint(t(6))
   e1=t(7+2*nr)
   e2=t(5+2*nr+2*np)
   ip=2
   ir=1
   call terpa(s1,eth,enext,idis,t,ip,ir)
   sc=0
   do j=1,nm
      do k=1,999
         if (lst(j).lt.851) then
            if (k.gt.1) exit
            i=lst(j)
         else
            ! lump: sum of its components
            if (mtl(k).ne.lst(j)) cycle
            i=k
         endif
         call rdtab1(npend,matd,i,t,ntt)
         ip=2
         ir=1
         y=0
         if (eth.ge.t(7+2*nint(t(5)))) call terpa(y,eth,enext,idis,t,ip,ir)
         sc=sc+y
      enddo
   enddo
   cov=0
   if (s1.gt.0) cov=sc/s1
   if (cov.lt.cmin) then
      write(strng,'(''no mt1 in mf33; mf33 partials give'',f7.2,&
        &''% of sigma1'')') 100*cov
      call mess('addmt1',strng,'at 0.0253 eV: mt1 not derived')
      deallocate(b)
      return
   endif
   write(nsyso,'(/'' mt1 derived (no mt1 in mf33) from the mf33 '',&
     &''reactions'',20i4/(5x,20i4))') (lst(j),j=1,nm)
   write(nsyso,'('' coverage of sigma1 at 0.0253 eV'',f8.3,'' %'')')&
     100*cov

   !--copy the material to unit 18 with the mt1 section
   newu=18
   if (nendf.lt.0) newu=-newu
   call openz(newu,1)
   call repoz(nendf)
   call repoz(newu)
   call tpidio(nendf,0,0,b,nb,nw)
   call tpidio(0,newu,0,b,nb,nw)
   call findf(matd,1,451,nendf)
   done=.false.
   do
      call contio(nendf,0,0,b,nb,nw)
      if (math.ne.matd) exit
      if (mfh.eq.33.and.mth.gt.0.and..not.done) then
         ! [ZA AWR 0 0 0 NL=1], [0 0 0 1 NC=1 NI=0],
         ! [0 0 0 LTY=0 0 0], [E1 E2 0 0 2*NCI NCI / C MT ...]
         do k=1,6
            b(k+100)=b(k)
         enddo
         mts0=mth
         mth=1
         b(3)=0
         b(4)=0
         b(5)=0
         b(6)=1
         call contio(0,newu,0,b,nb,nw)
         b(1)=0
         b(2)=0
         b(3)=0
         b(4)=1
         b(5)=1
         b(6)=0
         call contio(0,newu,0,b,nb,nw)
         b(4)=0
         b(5)=0
         call contio(0,newu,0,b,nb,nw)
         b(1)=e1
         b(2)=e2
         b(3)=0
         b(4)=0
         b(5)=2*nm
         b(6)=nm
         do j=1,nm
            b(5+2*j)=1
            b(6+2*j)=lst(j)
         enddo
         call listio(0,newu,0,b,nb,nw)
         do while (nb.ne.0)
            call moreio(0,newu,0,b,nb,nw)
         enddo
         call asend(newu,0)
         done=.true.
         do k=1,6
            b(k)=b(k+100)
         enddo
         mth=mts0
      endif
      call contio(0,newu,0,b,nb,nw)
      if (mth.eq.0) cycle
      call tosend(nendf,newu,0,b)
   enddo
   call amend(newu,0)
   call atend(newu,0)
   nendf=newu
   call repoz(nendf)
   nc1=nm
   do j=1,nm
      mt1c(j)=lst(j)
   enddo
   ! mt1 also group-averaged by grpav when no gendf tape is given
   if (allocated(iga)) then
      if (nga+1.gt.size(iga)) call error('addmt1','too many reactions',' ')
      do j=nga,1,-1
         iga(j+1)=iga(j)
      enddo
      iga(1)=1
      nga=nga+1
   endif
   deallocate(b)
   return
   end subroutine addmt1

   subroutine rdtab1(itape,mat,mt,t,ntt)
   !--------------------------------------------------------------------
   ! Read the whole mf3 TAB1 of (mat,mt) from itape into the
   ! allocatable t (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::itape,mat,mt,ntt
   real(kr),dimension(:),allocatable::t
   ! internals
   integer::nb,nw,nx,nr,np
   real(kr),dimension(:),allocatable::p

   allocate(p(npage+50))
   call repoz(itape)
   call tpidio(itape,0,0,p,nb,nw)
   call findf(mat,3,mt,itape)
   call contio(itape,0,0,p,nb,nw)
   call tab1io(itape,0,0,p,nb,nw)
   nr=nint(p(5))
   np=nint(p(6))
   ntt=6+2*nr+2*np+npage+50
   if (allocated(t)) deallocate(t)
   allocate(t(ntt))
   t(1:nw)=p(1:nw)
   nx=nw
   do while (nb.ne.0)
      call moreio(itape,0,0,t(nx+1),nb,nw)
      nx=nx+nw
   enddo
   deallocate(p)
   return
   end subroutine rdtab1

   subroutine expmt1
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 1 Dec 2026): in the row of a derived mt1 (addmt1)
   ! a component that is itself derived in mf33 (akxy(j,j,k)=0, e.g.
   ! mt4 = mt51 + lump 851 in ENDF/B-VIII.1 U-238) is replaced by its
   ! own formula, so that mt1 is given in terms of reactions with
   ! covariance data (a derived component kept in the row has no
   ! covariance of its own: Var(mt1) was 36 % too low in U-238).
   !--------------------------------------------------------------------
   ! internals
   integer::i1,k,j,l,it
   logical::chg
   real(kr)::c
   real(kr),parameter::zero=0

   i1=0
   do j=1,nmt1
      if (mts(j).eq.1.and.mats(j).eq.0) i1=j
   enddo
   if (i1.eq.0) return
   do k=1,nek
      do it=1,10
         chg=.false.
         do j=1,nmt1
            if (j.eq.i1) cycle
            c=akxy(j,i1,k)
            if (c.eq.zero.or.akxy(j,j,k).ne.zero) cycle
            ! j derived in this range: substitute its formula
            do l=1,nmt1
               akxy(l,i1,k)=akxy(l,i1,k)+c*akxy(l,j,k)
            enddo
            akxy(j,i1,k)=0
            chg=.true.
         enddo
         if (.not.chg) exit
      enddo
   enddo
   return
   end subroutine expmt1

   subroutine covmt1(csig)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 30 Nov 2026): coverage of sigma_1 (gendf) by the
   ! mf33 partials of a derived mt1 (addmt1), per group; groups below
   ! 99 % are listed (the mt1 covariance is underestimated there: the
   ! reactions without mf33 have zero covariance).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides mess
   ! externals
   real(kr)::csig(ngn,*)
   ! internals
   integer::i,j,ig,i1,nlow,ig1,ig2
   real(kr)::s,cmn
   character(60)::strng
   real(kr),parameter::cmin=0.99e0_kr

   i1=0
   do i=1,nmt1
      if (mts(i).eq.1.and.mats(i).eq.0) i1=i
   enddo
   if (i1.eq.0) return
   nlow=0
   ig1=0
   ig2=0
   cmn=1
   write(nsyso,'(/'' mt1 derived: coverage of sigma1 by the mf33 '',&
     &''partials (%)''/'' group  coverage'')')
   do ig=1,ngn
      s=0
      do j=1,nc1
         do i=1,nmt1
            if (mts(i).eq.mt1c(j).and.mats(i).eq.0) s=s+csig(ig,i)
         enddo
      enddo
      if (csig(ig,i1).gt.0) then
         s=s/csig(ig,i1)
         write(nsyso,'(i6,f10.3)') ig,100*s
         if (s.lt.cmin) then
            nlow=nlow+1
            if (ig1.eq.0) ig1=ig
            ig2=ig
            cmn=min(cmn,s)
         endif
      endif
   enddo
   if (nlow.gt.0) then
      write(strng,'(''mt1:'',i4,'' groups ('',i4,''-'',i4,&
        &'') coverage<99%, min'',f6.1,''%'')') nlow,ig1,ig2,100*cmn
      call mess('covmt1',strng,'mt1 covariance underestimated there')
   endif
   return
   end subroutine covmt1

   subroutine gridd(neki)
   !--------------------------------------------------------------------
   ! Read through mfcov in version 5 or 6 format and extract the union
   ! energy grid for the derivation relations (NC-type sub-subsections
   ! with LTY=0), construct the matrix of derivation coefficients
   ! and extract the union energy grid from NI-type sub-subsections
   ! for fine-group covariance calculations.
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides repoz,error,sigfig,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::neki
   ! internals
   integer::nb,nw,nwscr,ir,nmtt,nsub,i,isub,izap
   integer::mat1,mt1,iok,nmtp,nc,ni,ic,lty,l,nt,matstd,mtstd
   integer::jtop,j,ii,nx,lb,nec,iloc,nl
   integer::ik,nr,irs,ilo,ihi,ntr,nim,ixm,ider,nder
   integer::jakj,mat2,ijk,ld1,ld,mt2,nl1
   integer::lres
   integer::ilfs,nfs,ient
   integer::nown
   real(kr)::elh,ehh
   character(60)::strng1,strng2
   ! (DLA, IAEA, 8 Dec 2026) nc formula ranges of a derived reaction
   integer::nder0
   real(kr)::dlo(10),dhi(10)
   integer,parameter::irmax=80
   real(kr)::el(irmax),eh(irmax)
   integer::nmtr(irmax),imtr(irmax),jak(irmax)
   integer,parameter::nxmax=5000
   real(kr)::x(nxmax)
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:,:),allocatable::ak
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::small5=1.e-5_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::zero=0

   !--allocate storage and initialize.
   if (iread.ne.1) then
      allocate(ak(nmtmax*2,irmax))
   endif
   ! modified (IAEA, D. Lopez Aldama, dlopezaldama@gmail.com)
   nwscr=5000000
   allocate(scr(nwscr))
   neki=0
   neni=0
   ir=0
   nmtt=nmt1
   ! number of subsections with mat1 = matd (DLA, IAEA, 9 Dec 2026)
   nown=0
   ! (DLA, IAEA, 30 Nov 2026)
   ient=0
   do i=1,nmtmax
      mzap(i)=0
      mlfs(i)=0
      c2zap(i)=0
   enddo
   call repoz(nendf)
   call tpidio(nendf,0,0,scr,nb,nw)

   if (mfcov.eq.34) then
   !--get ltt, lct and (maybe) transition energy, eltt4, between
   !  Legendre and probability distribution representations.
      call findf(matd,4,mt34,nendf)
      call contio(nendf,0,0,scr,nb,nw)
      ltt4=l2h
      call contio(nendf,0,0,scr,nb,nw)
      lct4=l2h
      eltt4=emaxx
      if (ltt4.eq.3) then
         call tab2io(nendf,0,0,scr,nb,nw)
         ii=n2h
         do i=1,ii
            call listio(nendf,0,0,scr,nb,nw)
         enddo
         eltt4=c2h
      endif
   endif

   call findf(matd,mfcov,0,nendf)
   ld=0
   ld1=0
   mat2=0
   mt2=0
   ! modified (DLA, IAEA, 30 Nov 2026): mf34 order and frames
   nl34=0
   lct11=-1
   lctlo=99
   lcthi=-1

   !--loop over sections.
  110 continue
   call contio(nendf,0,0,scr,nb,nw)
   if (mfh.eq.0.and.iread.eq.1) then
      deallocate(scr)
      go to 610
   endif
   ! modified (DLA, IAEA, 1 Dec 2026): mf34 reaction mt34
   if (mfcov.eq.34 .and. mth.gt.0 .and. mth.lt.mt34) then
     call tosend(nendf,0,0,scr)
     go to 110
   elseif (mfcov.eq.34 .and. mth.ne.mt34) then
     call tofend(nendf,0,0,scr)
     go to 450
   elseif (mfcov.eq.34) then
     ltt34=l2h
   endif
   if (mfh.eq.0) go to 450
   ! ignore components of a lumped reaction
   izap=0
   nfs=1
   if (mfcov.eq.35) then
      nsub=n1h
   else
      nsub=n2h  !NMT1 in the manual
      if (mfcov.eq.40) then
         ! modified (DLA, IAEA, 30 Nov 2026): the ns subsections (final
         ! states) are read in the loop below, each one a reaction entry
         ! (mts, mzap=izap, mlfs=lfs); only the first one was read and
         ! the CONT of the second one was taken as a sub-subsection.
         za=c1h
         nfs=n1h
         nsub=1
         if (nfs.gt.1.and.iread.ne.0) call error('gridd',&
           'mf40 with several final states (ns>1) needs iread=0',' ')
      endif
   endif
   if (nsub.eq.0) go to 410
   if (iread.ne.1) go to 130
   do 120 i=1,nmt
      if (mth.eq.mts(i)) then
         ient=i
         go to 160
      endif
  120 continue
   go to 420
  130 continue
   nmt=nmt+1
   nmt1=nmt1+1
   if (nmt1.gt.nmtmax)&
     call error('gridd','too many reaction types.',' ')
   if (iread.eq.2) then
      do i=1,nmtt
         mats(nmt+nmtt+1-i)=mats(nmt+nmtt-i)
         mts(nmt+nmtt+1-i)=mts(nmt+nmtt-i)
      enddo
   endif
   mats(nmt)=0
   mts(nmt)=mth
   mzap(nmt)=izap
   ient=nmt
  160 continue

   !--angular distribution covariances
   if (mfcov.eq.34) then
      if (nsub.gt.1) call error('gridd','not coded for nmt1>1 of mf=34',' ')
      call contio(nendf,0,0,scr,nb,nw)
      mat2=l1h  !MAT1 in the manual
      mt2=l2h   !MT1  in the manual
      ! mat1 = own material taken as mat1=0 (DLA, IAEA, 9 Dec 2026)
      if (mat2.eq.matd) then
         mat2=0
         nown=nown+1
      endif
      nl=n1h
      nl1=n2h
      nl34=nl  ! (DLA, IAEA, 30 Nov 2026)
      nsub=nl*nl1
      if (mth.eq.mt2) nsub=nl*(nl+1)/2
   endif

   !--loop over subsections
   do 310 ilfs=1,nfs
   if (mfcov.eq.40) then
      ! subsection [QM QI IZAP LFS 0 NL] (DLA, IAEA, 30 Nov 2026)
      call contio(nendf,0,0,scr,nb,nw)
      if (ilfs.gt.1) then
         nmt=nmt+1
         nmt1=nmt1+1
         if (nmt1.gt.nmtmax)&
           call error('gridd','too many reaction types.',' ')
         mats(nmt)=0
         mts(nmt)=mth
         ient=nmt
      endif
      mzap(ient)=l1h
      mlfs(ient)=l2h
      nsub=n2h
   endif
   do 300 isub=1,nsub
   if (mfcov.ne.35) call contio(nendf,0,0,scr,nb,nw)
   if (mfcov.eq.34.and.mth.eq.0) go to 110
   iok=1
   if (mfcov.eq.34) then
      mat1=mat2
      mt1=mt2
      ld=l1h    !L1  in the manual
      ld1=l2h   !L11 in the manual
      lct34=n1h
      ! modified (DLA, IAEA, 30 Nov 2026): keep the frames
      if (ld.eq.1.and.ld1.eq.1) lct11=lct34
      if (ld.ge.1.and.ld1.ge.1) then
         ! resolved frame (lct=0: as mf4)
         lres=lct34
         if (lres.eq.0) lres=lct4
         if (lres.ne.1) lres=2
         lctlo=min(lctlo,lres)
         lcthi=max(lcthi,lres)
      endif
      ni=n2h
      nc=0
      go to 290
   else if (mfcov.eq.35) then
      mat1=0
      mt1=mth
   else
      mat1=l1h
      mt1=l2h
      ! ENDF-6 (33.3.1, 40.3): mat1=0 shall be used for mat1=mat.  Some
      ! evaluations give their own mat number; it was taken as another
      ! material and the subsection was dropped without a message.  Now
      ! mat1=matd is taken as mat1=0, with a message (DLA, IAEA,
      ! 9 Dec 2026)
      if (mat1.eq.matd) then
         mat1=0
         nown=nown+1
      endif
      ! sub-subsection [XMF1 XLFS1 MAT1 MT1 NC NI]: xmf1=0 (or 10) is
      ! an mf10 cross section; mf3 partners are not coded
      ! (DLA, IAEA, 30 Nov 2026)
      if (mfcov.eq.40.and.nint(c1h).ne.0.and.nint(c1h).ne.10)&
        call error('gridd','mf40 covariance with an mf3 reaction',&
        '(xmf1=3) is not coded')
   endif
   if (mt1.eq.0) call error('gridd','illegal mt1=0.',' ')
   if (iread.gt.0) go to 161
   if (mat1.gt.0) go to 175
   go to 180
  161 continue
   if (iread.gt.1) go to 165
   if (mat1.gt.0) go to 175
   do 162 i=1,nmt
   if (mt1.eq.mts(i)) go to 180
  162 continue
   go to 175
  165 continue
   if (mat1.eq.0) go to 180
   nmtp=nmt+1
   do 170 i=nmtp,nmt1
   if (mat1.eq.mats(i).and.mt1.eq.mts(i)) go to 180
  170 continue
   ! covariance matrix for mat1-mt1 is present in mfcov , but is
   ! not wanted by user.  flag this case by setting iok=0, in order
   ! to avoid adding unnecessary points to the union energy grid.
  175 continue
   iok=0
  180 continue
   if (mfcov.eq.35) then
      nc=0
      ni=1
   else
      nc=n1h
      ni=n2h
   endif
   nder0=0
   if (nc.eq.0) go to 290

   !--loop over nc sub-subsections
   do 210 ic=1,nc
      call contio(nendf,0,0,scr,nb,nw)
      lty=l2h
      if (lty.gt.3) then
         write(nsyso,'(/'' ***error in gridd***covariances of reaction mt='',&
           &i3,'' with (mat1='',i4,'' mt1='',i3,'')''/&
           &4x,''cannot be calculated.  not coded for lty='',i3)')&
           mth,mat1,mt1,lty
         write(nsyse,'(/'' ***error in gridd***covariances of reaction mt='',&
           &i3,'' with (mat1='',i4,'' mt1='',i3,'')''/&
           &4x,''cannot be calculated.  not coded for lty='',i3)')&
           mth,mat1,mt1,lty
         call error('gridd',' ',' ')
      endif
      call listio(nendf,0,0,scr,nb,nw)
      l=1
      do while (nb.ne.0)
         l=l+nw
         if (l.gt.nwscr) call error('gridd','nc subsection too big',&
           'see nwscr')
         call moreio(nendf,0,0,scr(l),nb,nw)
      enddo
      continue
      if (iok.eq.0) go to 210
      if (mfcov.eq.34) then
         ! modified (DLA, IAEA, 30 Nov 2026): all orders up to lmxp
         if (ld.gt.lmxp.or.ld1.gt.lmxp) go to 210
      endif
      nt=2
      call merge(scr(1),nt,nxmax,eni,neni,nenimx,ndig,zero,zero)
      elh=sigfig(c1h,ndig,0)
      ehh=sigfig(c2h,ndig,0)
      if (lty.eq.0) then
         ! (DLA, IAEA, 8 Dec 2026) range of the formula of a derived
         ! reaction, checked against its ni data below
         if (mat1.eq.0.and.mt1.eq.mth) then
            nder0=nder0+1
            if (nder0.le.10) then
               dlo(nder0)=elh
               dhi(nder0)=ehh
            endif
         endif
         go to 260
      endif
      matstd=l1h
      mtstd=l2h
      if (nstan.eq.0) then
         write(nsyso,'(/&
           &'' ***error in gridd***cannot calculate covariances of '',&
           &''reaction mt='',i3,'' with'',/4x,''mt1='',i3,&
           &'' because nstan=0.  to proceed, mount an endf tape '',&
           &''containing'',/4x,''the standard'',&
           &'' reaction (matstd=,i4,8h, mtstd=,i3,16h) on unit nstan.''/&
           &4x,''if necessary matstd and mtstd can be redefined on input '',&
           &''card 11.'')') mth,mt1,matstd,mtstd
         write(nsyse,'(/&
           &'' ***error in gridd***cannot calculate covariances of '',&
           &''reaction mt='',i3,'' with'',/4x,''mt1='',i3,&
           &'' because nstan=0.  to proceed, mount an endf tape '',&
           &''containing'',/4x,''the standard'',&
           &'' reaction (matstd=,i4,8h, mtstd=,i3,16h) on unit nstan.''/&
           &4x,''if necessary matstd and mtstd can be redefined on input '',&
           &''card 11.'')') mth,mt1,matstd,mtstd
         call error('gridd',' ',' ')
      endif
      if (lty.eq.1) call grist(matstd,mtstd,nxmax,elh,ehh,scr,x)
      if (lty.eq.2) call grist(matstd,mtstd,nxmax,zero,zero,scr,x)
      go to 210
  260 continue
      if (iread.eq.1) go to 210
      ir=ir+1
      if (ir.gt.irmax) call error('gridd',&
        'too many formulas in nc-type sub-subsections with lty=0.',' ')
      imtr(ir)=nmt
      el(ir)=elh
      eh(ir)=ehh
      nmtr(ir)=n2h
      if (n2h.gt.nmtmax) call error('gridd',&
        'too many mt-numbers in nc-type subsections with lty=0.',' ')

      !--save the derivation formula for later processing.
      jtop=n1h
      do j=1,jtop
         ak(j,ir)=scr(j+6)
      enddo
      nt=2
      call merge(scr(1),nt,nxmax,ek,neki,nkmax,ndig,zero,zero)
  210 continue
  290 continue
   if (ni.eq.0) go to 300

   !--loop over ni sub-subsections
   do 350 ii=1,ni
      call listio(nendf,0,0,scr,nb,nw)
      if (mfh.eq.35) then
         if (n2h.gt.ncove) ncove=n2h
      endif
      l=1
      do while (nb.ne.0)
         l=l+nw
         if (l.gt.nwscr) call error('gridd','ni subsection too big',&
           'see nwscr')
         call moreio(nendf,0,0,scr(l),nb,nw)
      enddo
      ! (DLA, IAEA, 8 Dec 2026) non-zero ni data of a derived reaction
      ! in the range of its nc formula (lty=0): not used by covcal
      ! there (the covariance is the one of the sum of its parts);
      ! reported as an evaluation issue (zero data are not reported)
      if (nder0.gt.0.and.mfcov.ne.35) call nidrv
      if (iok.eq.0) go to 350
      if (mfcov.eq.34) then
         ! modified (DLA, IAEA, 30 Nov 2026): all orders up to lmxp
         if (ld.gt.lmxp.or.ld1.gt.lmxp) go to 350
      endif
      nx=n2h
      if (nx.gt.nxmax) call error('gridd','nx is too large',&
            'increase nxmax')
      lb=l2h
      ! added (DLA, IAEA, 30 Nov 2026): lb=9 (ENDF-6 2023, short-range
      ! variance ~ 1 - dE_j/dE_k) cannot be summed over union groups;
      ! not coded (no evaluation uses it at present).
      if (lb.eq.9) call error('gridd','lb=9 is not coded',&
        'in NJOY2016-IAEA/NDS (ENDF-6 short-range variance)')
      if (lb.lt.5.or.lb.eq.8) then
         do i=1,nx
            x(i)=scr(2*i+5)
         enddo
         nl=l1h
         nx=nx-nl
         call merge(x,nx,nxmax,eni,neni,nenimx,ndig,zero,zero)
         call merge(x(1+nx),nl,nxmax,eni,neni,nenimx,ndig,zero,zero)
      else
         call merge(scr(7),nx,nxmax,eni,neni,nenimx,ndig,zero,zero)
         if (lb.eq.5) go to 350
         if (mfcov.eq.35.and.lb.eq.7) go to 350
         nec=(n1h-1)/nx
         iloc=7+nx
         call merge(scr(iloc),nec,nxmax,eni,neni,nenimx,ndig,zero,zero)
      endif
  350 continue
  300 continue
  310 continue
  410 continue
   call contio(nendf,0,0,scr,nb,nw)
   go to 110
  420 continue
   call tosend(nendf,0,0,scr)
   go to 110

   !--set up coefficients for derived cross sections.
  450 continue
   call repoz(nendf)
   call tpidio(nendf,0,0,scr,nb,nw)
   deallocate(scr)
   if (neki.gt.0.and.small5+small5/1000.lt.ek(1)) then
      ! if necessary, increment neki so that a default coefficient
      ! table is produced for the energy range 10**-5 eV to ek(1),
      ! plus redefine the ek(neki) array to include this interval.
      neki=neki+1
      do ijk=neki,2,-1
         ek(ijk)=ek(ijk-1)
      enddo
      ek(1)=small5
   endif
   nek=neki-1
   if (neki.eq.0) nek=1
   allocate(akxy(nmt1,nmt1,nek))
   do ik=1,nek
      do i=1,nmt1
         do j=1,nmt1
            akxy(j,i,ik)=0
            if (i.eq.j) akxy(j,i,ik)=1
         enddo
      enddo
   enddo
   if (neki.gt.0) go to 500
   ek(1)=small
   ek(2)=big
   go to 600

   !--reconstruct full akxy table.
  500 continue
   nr=ir
   do 590 ir=1,nr
      irs=ir
      ilo=0
      do
         ilo=ilo+1
         if (el(ir).eq.ek(ilo)) exit
      enddo
      ihi=ilo
      do
         ihi=ihi+1
         if (eh(ir).eq.ek(ihi)) exit
      enddo
      ihi=ihi-1
      ntr=nmtr(ir)
      do 560 nim=1,ntr
         ixm=nint(ak(2*nim,ir))
         do 550 i=1,nmt
            jak(nim)=i
            if (ixm.eq.mts(i)) go to 560
  550    continue
         write(strng1,&
           '(''mt'',i3,'' referenced in derivation formula'')') ixm
         write(strng2,&
           '(''for range '',i2,'' does not appear in mfcov'')') irs
         call error('gridd',strng1,strng2)
  560 continue
      ider=imtr(ir)
      nder=nmtr(ir)
      do i=ilo,ihi
         do j=1,nder
            jakj=jak(j)
            akxy(jakj,ider,i)=ak(2*j-1,ir)
         enddo
         akxy(ider,ider,i)=0
      enddo
  590 continue
  600 continue
   deallocate(ak)
  610 continue
   if (allocated(scr)) deallocate(scr)
   if (nown.gt.0) then
      write(strng1,'(i6,'' subsections with mat1 = own mat'',i5)')&
        nown,matd
      strng2='taken as mat1=0 (ENDF-6: mat1=0 shall be used)'
      call mess('gridd',strng1,strng2)
   endif
   return

   contains

   subroutine nidrv
   ! (DLA, IAEA, 8 Dec 2026) message when the ni sub-subsection in scr
   ! (list record as read above) has non-zero data in the range of an
   ! nc formula (lty=0) of the same reaction
   integer::lbx,np,k,id,ne1,ne2,nf
   real(kr)::e1,e2
   logical::hit
   real(kr),parameter::zero=0
   lbx=nint(scr(4))
   np=nint(scr(6))
   hit=.false.
   if (lbx.lt.5.or.lbx.eq.8) then
      ! (E_k,F_k) pairs: F_k applies on [E_k,E_k+1]
      do k=1,np-1
         if (scr(8+2*(k-1)).eq.zero) cycle
         e1=scr(7+2*(k-1))
         e2=scr(7+2*k)
         do id=1,min(nder0,10)
            if (e1.lt.dhi(id).and.e2.gt.dlo(id)) hit=.true.
         enddo
      enddo
   else if (lbx.eq.5.or.lbx.eq.6) then
      ! energies, then the matrix: any non-zero value, grid overlapping
      ne1=np
      ne2=0
      if (lbx.eq.6) ne2=(nint(scr(5))-1)/np
      nf=nint(scr(5))-ne1-ne2
      if (lbx.eq.5) nf=nint(scr(5))-ne1
      e1=scr(7)
      e2=scr(6+ne1)
      do id=1,min(nder0,10)
         if (e1.lt.dhi(id).and.e2.gt.dlo(id)) then
            do k=1,nf
               if (scr(6+ne1+ne2+k).ne.zero) hit=.true.
            enddo
         endif
      enddo
   endif
   if (hit) then
      write(strng1,'(''mf'',i2,'' mt'',i4,'': ni data (lb='',i2,'') in the'',&
        &'' range of'')') mfh,mth,lbx
      write(strng2,'(''its nc formula (lty=0), not used there (eval.'',&
        &'' issue)'')')
      call mess('gridd',strng1,strng2)
   endif
   end subroutine nidrv

   end subroutine gridd

   subroutine eni34(imode34)
   !--------------------------------------------------------------------
   ! (DLA, IAEA, 3 Dec 2026) scan of mf34/mt34:
   ! imode34=1 (il0=2, mfcov=33): merge the energies of the
   ! sub-subsections of mf34/mt34 into the mfcov energy grid eni, so
   ! that the output groups (user groups + mf33 energies, as ign=-1)
   ! also contain the mf34 energies: the fine grid U on which the
   ! mfcov=34 run with il0=2 combines mf33 and mf34.
   ! imode34=0 (il0>=1, mfcov=34): count the l=0 blocks of subsections
   ! with mt1 /= mt34 (nxl034; correlation of the angular shape with
   ! another reaction, not processed: no evaluation gives them).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides repoz,error,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::imode34
   ! internals
   integer::l0b,l1b
   character(60)::strng
   integer::nb,nw,nmt1,ks,nl,nl1,mt1,nbk,ib,ni,ii,lb,nx,ne,i,l,nwscr,nadd
   real(kr),dimension(:),allocatable::scr,x
   real(kr),parameter::zero=0

   nwscr=200000
   allocate(scr(nwscr),x(nwscr))
   call repoz(nendf)
   call findf(matd,34,mt34,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   nmt1=n2h
   nadd=0
   do ks=1,nmt1
      call contio(nendf,0,0,scr,nb,nw)
      mt1=l2h
      nl=n1h
      nl1=n2h
      if (mt1.eq.mt34) then
         nbk=nl*(nl+1)/2
      else
         nbk=nl*nl1
      endif
      do ib=1,nbk
         call contio(nendf,0,0,scr,nb,nw)
         ni=n2h
         l0b=l1h
         l1b=l2h
         if (mt1.ne.mt34.and.(l0b.eq.0.or.l1b.eq.0)) nxl034=nxl034+1
         do ii=1,ni
            l=1
            call listio(nendf,0,0,scr(l),nb,nw)
            do while (nb.ne.0)
               l=l+nw
               if (l.gt.nwscr) call error('eni34','list too big',' ')
               call moreio(nendf,0,0,scr(l),nb,nw)
            enddo
            lb=nint(scr(4))
            nx=nint(scr(5))
            ne=nint(scr(6))
            if (mt1.ne.mt34.or.imode34.eq.0) cycle
            if (lb.eq.5.or.lb.eq.6) then
               do i=1,ne
                  x(i)=scr(6+i)
               enddo
            else
               ne=nx/2
               do i=1,ne
                  x(i)=scr(5+2*i)
               enddo
            endif
            nadd=nadd+ne
            call merge(x,ne,nwscr,eni,neni,nenimx,ndig,zero,zero)
         enddo
      enddo
   enddo
   call repoz(nendf)
   call tpidio(nendf,0,0,scr,nb,nw)
   deallocate(scr,x)
   if (nxl034.gt.0) then
      write(strng,'(''mf34/mt'',i2.2,'':'',i3,'' l=0 blocks with mt1'',&
        &'' /= mt34'')') mt34,nxl034
      call mess('eni34',strng,'not processed (correlation with another'//&
        ' reaction, not coded)')
   endif
   return
   end subroutine eni34

   subroutine rdin34
   !--------------------------------------------------------------------
   ! il0=2, mfcov=34 (DLA, IAEA, 3 Dec 2026): read on nin the tape of
   ! the mfcov=33 run with il0=2: the groups (the fine union grid U,
   ! mf1/mt451), the mf3 cross section of mt34 on U and the mf33
   ! covariance (mt34,mt34) on U, stored relative (xu34); the U
   ! energies are merged into eni, so that the union grid of this run
   ! is U (checked in chku34).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides repoz,error
   use endf ! provides endf routines and variables
   ! internals
   integer::nb,nw,nwb,loc,irel,ig,igp,ig2lo,i,mt1,mat1,nsub,ks,nx,nf33
   character(60)::strng
   real(kr),dimension(:),allocatable::b,x
   real(kr),parameter::zero=0

   nwb=20000
   allocate(b(nwb))
   !--groups (mf1/mt451 head: l2 = irelco; list: ngn and the bounds)
   call repoz(nin)
   call findf(matd,1,451,nin)
   call contio(nin,0,0,b,nb,nw)
   irel=l2h
   loc=1
   call listio(nin,0,0,b(loc),nb,nw)
   do while (nb.ne.0)
      loc=loc+nw
      if (loc.gt.nwb-npage) call error('rdin34','mf1 list too big',' ')
      call moreio(nin,0,0,b(loc),nb,nw)
   enddo
   ngu34=nint(b(3))
   if (allocated(eu34)) deallocate(eu34)
   allocate(eu34(ngu34+1))
   do ig=1,ngu34+1
      eu34(ig)=b(6+ig)
   enddo
   !--cross section of mt34 (one list record)
   call findf(matd,3,mt34,nin)
   loc=1
   call listio(nin,0,0,b(loc),nb,nw)
   do while (nb.ne.0)
      loc=loc+nw
      if (loc.gt.nwb-npage) call error('rdin34','mf3 list too big',' ')
      call moreio(nin,0,0,b(loc),nb,nw)
   enddo
   if (nint(b(5)).ne.ngu34) call error('rdin34',&
     'mf3 of mt34 on nin','with a group number /= mf1')
   if (allocated(su34)) deallocate(su34)
   allocate(su34(ngu34))
   do ig=1,ngu34
      su34(ig)=b(6+ig)
   enddo
   !--mf33 (mt34,mt34): head, then for each second reaction a cont
   !--(0,0,mat1,mt1,0,ngn) and the rows (0,0,nx,ig2lo,nx,ig), the last
   !--row (ig=ngn) always written
   call findf(matd,33,mt34,nin)
   call contio(nin,0,0,b,nb,nw)
   nsub=n2h
   if (allocated(xu34)) deallocate(xu34)
   allocate(xu34(ngu34,ngu34))
   xu34=0
   nf33=0
   do ks=1,nsub
      call contio(nin,0,0,b,nb,nw)
      mat1=l1h
      mt1=l2h
      do
         loc=1
         call listio(nin,0,0,b(loc),nb,nw)
         do while (nb.ne.0)
            loc=loc+nw
            if (loc.gt.nwb-npage) call error('rdin34','mf33 row too big',' ')
            call moreio(nin,0,0,b(loc),nb,nw)
         enddo
         ig2lo=nint(b(4))
         nx=nint(b(5))
         ig=nint(b(6))
         if (mat1.eq.0.and.mt1.eq.mt34) then
            do i=1,nx
               igp=ig2lo+i-1
               xu34(ig,igp)=b(6+i)
            enddo
         endif
         if (ig.ge.ngu34) exit
      enddo
      if (mat1.eq.0.and.mt1.eq.mt34) then
         nf33=1
         exit
      endif
   enddo
   if (nf33.eq.0) then
      write(strng,'(''no mf33 (mt'',i3,'',mt'',i3,'') on nin'')') mt34,mt34
      call error('rdin34',strng,'(mfcov=33 run with il0=2 needed)')
   endif
   !--symmetric matrix (rows ig<=igp only on some tapes), relative
   do ig=1,ngu34
      do igp=ig+1,ngu34
         if (xu34(igp,ig).eq.zero) xu34(igp,ig)=xu34(ig,igp)
         if (xu34(ig,igp).eq.zero) xu34(ig,igp)=xu34(igp,ig)
      enddo
   enddo
   if (irel.eq.0) then
      do ig=1,ngu34
         do igp=1,ngu34
            if (su34(ig).ne.zero.and.su34(igp).ne.zero) then
               xu34(ig,igp)=xu34(ig,igp)/(su34(ig)*su34(igp))
            else
               xu34(ig,igp)=0
            endif
         enddo
      enddo
   endif
   if (irel.eq.0) then
      write(nsyso,'(/'' il0=2: nin tape read:'',i6,'' groups (fine'',&
        &'' grid U), mf3 and mf33 of mt'',i3,'' (absolute, made'',&
        &'' relative)'')') ngu34,mt34
   else
      write(nsyso,'(/'' il0=2: nin tape read:'',i6,'' groups (fine'',&
        &'' grid U), mf3 and mf33 of mt'',i3,'' (relative)'')') ngu34,mt34
   endif
   !--merge U into the mfcov energy grid
   allocate(x(ngu34+1))
   x=eu34
   nx=ngu34+1
   call merge(x,nx,nx,eni,neni,nenimx,ndig,zero,zero)
   deallocate(x,b)
   call repoz(nin)
   return
   end subroutine rdin34

   subroutine chku34
   !--------------------------------------------------------------------
   ! il0=2, mfcov=34 (DLA, IAEA, 3 Dec 2026): the union grid of this run
   ! (user groups + mf34 energies + U) must be the fine grid U of the
   ! nin tape in the range of the user groups (same groups, mt34 and
   ! tapes in both runs); iu34(ju) = index in U of the union group ju.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides error
   ! internals
   integer::ju,iu,nin1,nused
   character(60)::strng
   real(kr),parameter::eps=1.e-6_kr

   if (allocated(iu34)) deallocate(iu34)
   allocate(iu34(nunion))
   iu=1
   do ju=1,nunion
      do while (iu.le.ngu34)
         if (eu34(iu).ge.un(ju)*(1-eps)) exit
         iu=iu+1
      enddo
      if (iu.gt.ngu34) then
         write(strng,'(''union group'',i6,'' ('',1p,e12.5,'' eV)'')')&
           ju,un(ju)
         call error('chku34',strng,'not in the fine grid U of nin')
      endif
      if (abs(eu34(iu)-un(ju)).gt.eps*un(ju).or.&
        abs(eu34(iu+1)-un(ju+1)).gt.eps*un(ju+1)) then
         write(strng,'(''union group'',i6,1p,e12.5,'' -'',e12.5)')&
           ju,un(ju),un(ju+1)
         call error('chku34',strng,'not a group of U (same groups and'//&
           ' mt34 in both runs?)')
      endif
      iu34(ju)=iu
   enddo
   nin1=0
   do iu=1,ngu34
      if (eu34(iu).ge.un(1)*(1-eps).and.&
        eu34(iu+1).le.un(nunion+1)*(1+eps)) nin1=nin1+1
   enddo
   nused=nunion
   if (nin1.ne.nused) then
      write(strng,'(i6,'' groups of U in the range,'',i6,'' in the'',&
        &'' union'')') nin1,nused
      call error('chku34',strng,'same groups and mt34 in both runs?')
   endif
   write(nsyso,'(/'' il0=2: union grid ='',i6,'' groups of the fine'',&
     &'' grid U of nin (checked)'')') nunion
   return
   end subroutine chku34

   subroutine merge(x,nx,nxmax,y,ny,nymax,ndig,e1,e2)
   !--------------------------------------------------------------------
   ! Merge an energy grid in x with a previously existing one in y.
   ! Both grids are assumed to be in increasing order.
   !--------------------------------------------------------------------
   use util ! provides error,sigfig
   ! externals
   integer::nx,nxmax,ny,nymax,ndig
   real(kr)::x(*),y(*),e1,e2
   ! internals
   integer::j,i,jsave,isave,k,loc,ny1
   character(60)::strng
   real(kr),parameter::eps=1.e-5_kr
   real(kr),parameter::zero=0

   if (nx.eq.0) return
   j=0
   do 100 i=1,nx
   x(i)=sigfig(x(i),ndig,0)
   if (e1.eq.zero.and.e2.eq.zero) go to 110
   if (x(i).le.e1) go to 100
   if (x(i).ge.e2) go to 120
  110 continue
   j=j+1
   x(j)=x(i)
  100 continue
  120 continue
   nx=j
   if (ny.gt.0) go to 140
   if (nx.gt.nxmax) call error('merge','x storage exceeded.',' ')
   do i=1,nx
      y(i)=x(i)
   enddo
   ny=nx
   go to 200

  140 continue
   j=0
   do 180 i=1,nx
  150 continue
   j=j+1
   if (j.gt.ny) go to 170
   if (y(j).lt.x(i)) go to 150
   if (y(j).eq.x(i)) go to 180
   if (abs(y(j)-x(i)).le.eps*y(j)) go to 180
   ! insert x(i) in the y array.
   if (ny.eq.nymax) call error('merge','y storage exceeded.',' ')
   do k=j,ny
      loc=ny+j-k
      y(loc+1)=y(loc)
   enddo
  170 continue
   ny=ny+1
   y(j)=x(i)
  180 continue

   !--check grid for data inconsistencies
  200 continue
   ny1=ny-1
   do i=1,ny1
      isave=i
      do j=i,ny
         jsave=j
         if (y(i).gt.y(j)) then
            write(strng,&
              '(''y('',i4,'')='',1p,e12.4,'' lt y('',i4,'')='',&
              &1p,e12.4)') jsave,y(jsave),isave,y(isave)
            call error('merge',strng,' ')
         endif
      enddo
   enddo
   return
   end subroutine merge

   subroutine grist(matstd,mtstd,nxmax,el,eh,scr,x)
   !--------------------------------------------------------------------
   ! Merge the energy grid from the standard tape nstan into the union
   ! energy grid from nendf.
   !--------------------------------------------------------------------
   use util ! provides repoz,mess,error,sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::matstd,mtstd,nxmax
   real(kr)::el,eh,scr(*),x(*)
   ! internals
   integer::nb,nw,i,nsub,il,mat1,mt1,nc,ni,ic,lty,nt,ii
   integer::l,lb,nx,nec,iloc,nl,idone
   real(kr)::zero
   character(60)::strng
   real(kr),parameter::small=1.e-10_kr

   call repoz(nstan)
   call tpidio(nstan,0,0,scr,nb,nw)

   !--redefine standard if necessary
   if (nas.gt.0) then
      i=0
      idone=0
      do while (i.lt.nas.and.idone.eq.0)
         i=i+1
         if (matstd.eq.matb(i).and.mtstd.eq.mtb(i)) then
            write(strng,'(''standards reaction (,'',i4,'','',i3,&
              &'') replaced by ('',i4,'','',i3,'')'')')&
              matstd,mtstd,matc(i),mtc(i)
            call mess('grist',strng,' ')
            matstd=matc(i)
            mtstd=mtc(i)
            idone=1
         endif
      enddo
   endif
   call findf(matstd,mfcov,mtstd,nstan)
   call contio(nstan,0,0,scr,nb,nw)
   nsub=n2h
   if (nsub.le.0) call error('grist','standards tape bad.',' ')

   !--loop over subsections
   il=0
   idone=0
   do while (il.lt.nsub.and.idone.eq.0)
      il=il+1
      call contio(nstan,0,0,scr,nb,nw)
      mat1=l1h
      mt1=l2h
      nc=n1h
      ni=n2h

      !--read and merge energies from the nc-type sub-subsections
      if (nc.gt.0) then
         do ic=1,nc
            call contio(nstan,0,0,scr,nb,nw)
            lty=l2h
            call listio(nstan,0,0,scr,nb,nw)
            do while (nb.ne.0)
               call moreio(nstan,0,0,scr(3),nb,nw)
            enddo
            if (il.ne.1) then
               if (mat1.eq.matc(1).and.mt1.eq.mtc(1).and.lty.eq.3) then
                  ety1=sigfig(c1h,ndig,0)
                  ety2=sigfig(c2h,ndig,0)
                  nt=2
                  zero=0
                  call merge(scr,nt,nxmax,eni,neni,nenimx,ndig,&
                    zero,zero)
               endif
            endif
         enddo
      endif

      !--read and merge the energies from the ni sub-subsections
      if (ni.eq.0.and.il.eq.1) then
         write(strng,'(''matstd='',i4,'', mtstd='',i3)') matstd,mtstd
         call error('grist','illegal ni=0 in the standard',strng)
      endif
      if (ni.ne.0) then
         do ii=1,ni
            call listio(nstan,0,0,scr,nb,nw)
            l=1
            do while (nb.ne.0)
               l=l+nw
               call moreio(nstan,0,0,scr(l),nb,nw)
            enddo
            continue
            if (il.le.1) then
               lb=l2h
               nx=n2h
               if (lb.eq.0) call error('grist','illegal lb=0.',' ')
               if (lb.ge.5.and.lb.ne.8) then
                  call merge(scr(7),nx,nxmax,eni,neni,nenimx,ndig,el,eh)
                  if (lb.ne.5) then
                     nec=(n1h-1)/nx
                     iloc=7+nx
                     call merge(scr(iloc),nec,nxmax,eni,neni,nenimx,&
                       ndig,el,eh)
                  endif
               else
                  do i=1,nx
                     x(i)=scr(2*i+5)
                  enddo
                  nl=l1h
                  nx=nx-nl
                  call merge(x(1),nx,nxmax,eni,neni,nenimx,ndig,el,eh)
                  call merge(x(1+nx),nl,nxmax,eni,neni,nenimx,ndig,&
                    el,eh)
               endif
            endif
         enddo
         if (el.gt.small) idone=1
         if (nas.eq.0) idone=1
         if (matb(1).ge.0) idone=1
         if (matstd.ne.-matb(1).or.mtstd.ne.-mtb(1)) idone=1
      endif
   enddo
   return
   end subroutine grist

   subroutine lumpmt
   !--------------------------------------------------------------------
   ! Read through the File 33 MTs and store the list of component MTs
   ! making up the lumped MTs.
   !--------------------------------------------------------------------
   use util ! provides error,openz,repoz
   use endf ! provides endf routines and variables
   ! internals
   integer::nb,nw,i,nwl,max,mt1,l,mtl,k,j,loc1,loc
   character(4)::cid(17),bl='    '
   real(kr)::rid(17)
   real(kr),dimension(:),allocatable::scr
   equivalence (cid(1),rid(1))

   nwl=nlump*nlmt
   allocate(lmt(nwl))
   nw=2*npage+50
   allocate(scr(nw))
   do i=1,nwl
      lmt(i)=0
   enddo
   call findf(matd,mfcov,0,nendf)
   max=0

   !--loop over mts
  110 continue
   call contio(nendf,0,0,scr,nb,nw)
   if (mfh.eq.0) go to 200
   mt1=l2h
   if (mt1.lt.851.or.mt1.gt.870) go to 140
   do 120 l=1,nlump
   mtl=lump(1+2*(l-1))
   if (mt1.ne.mtl) go to 120
   lump(1+2*(l-1)+1)=lump(1+2*(l-1)+1)+1
   k=lump(1+2*(l-1)+1)
   if (k.gt.nlmt) call error('lumpmt','storage exceeded.',' ')
   if (k.gt.max) max=k
   lmt(nlmt*(l-1)+k)=mth
   ! set this mth in mts negative
   do 130 j=1,nmt
   if (mts(j).ne.mth) go to 130
   mts(j)=-mts(j)
   if (mats(j).eq.0) mats(j)=-1
   if (mats(j).gt.0) mats(j)=-mats(j)
   go to 140
  130 continue
  120 continue
  140 continue
   call tosend(nendf,0,0,scr)
   go to 110

   !--determine the maximum no. of words needed
  200 continue
   if (max.ne.nlmt) then
      ! squeeze storage
      loc1=max
      do l=2,nlump
         loc=nlmt*(l-1)
         do j=1,max
            lmt(j+loc1)=lmt(j+loc)
         enddo
         loc1=loc1+max
      enddo
      nwl=max*nlump
      nlmt=max
   endif
   ! copy mfcov to nscr3 for use in lumpxs
   nscr3=15
   if (nendf.lt.0) nscr3=-nscr3
   call openz(nscr3,1)
   call repoz(nscr3)
   do i=1,17
      read(bl,'(a4)') cid(i)
   enddo
   math=0
   mfh=0
   mth=0
   nsc=0
   call tpidio(0,0,nscr3,rid,nb,nw)
   call findf(matd,mfcov,0,nendf)
   call contio(nendf,0,nscr3,scr,nb,nw)
   call tofend(nendf,0,nscr3,scr)
   call amend(0,nscr3)
   call atend(0,nscr3)
   call repoz(nscr3)
   deallocate(scr)
   return
   end subroutine lumpmt

   subroutine covcal
   !--------------------------------------------------------------------
   ! Calculate absolute covariances in the union-group structure.
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides openz,repoz,error,mess,timer
   use endf ! provides endf routines and variables
   ! internals
   integer::nmts,nb,nw,nwi,mfd,mtd,is,nl,i,mtl,il,mat1,mt1
   integer::nc,ni,iok,kmt1,li,l,lty,ic,ltyi,np,locli,jg
   integer::jh,loci,lt,lb,locip4,locip6,nk1,k,k2,locnec,nl1
   integer::ifloc,nlt,nk,nlt1,locl,lend,loclp4,loclp6
   integer::l2,m,m2,jgend,ih,ibase,ij,kmtb,isrrr,namx
   integer::mat2,mt2,nlg1,nlg2,ld,ld1,izap,izero,ifoundmf34
   integer::lctb,n0blk,nskblk,nusblk,nsk034
   integer::ib,lx,lx1
   integer::nfs40,ifs40,lfs40,lfs1,nmatch
   real(kr)::eg,xcv,time,de,flux,dne,sx
   real(kr),dimension(:),allocatable::f31,s31,v31
   character(70)::strng,strng2
   integer,parameter::locm=100
   integer::loc(locm)
   real(kr),dimension(:),allocatable::sig1,scr2,scr
   real(kr),dimension(:),allocatable::alp1,alp2
   real(kr),dimension(:),allocatable::egt
   real(kr),dimension(:),allocatable::b
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0

   !--initialize
   ifoundmf34=0
   izero=0
   lctb=0
   n0blk=0
   nskblk=0
   nusblk=0
   nsk034=0
   ! il0 counters reset for every errorr run (they were reset only with
   ! legord>1 or il0>=1: stale l=0 message in a later il0=0 run of
   ! the same job; output tapes not affected) (DLA, IAEA, 5 Dec 2026)
   nz034=0
   z00m34=0
   nscr2=13
   if (ngout.lt.0) nscr2=-nscr2
   nscr1=11*imode
   call openz(nscr1,1)
   call openz(nscr2,1)
   call repoz(nscr1)
   nmts=0
   za=0
   nwi=nunion+1
   nw=nwi
   if ((npage+50).gt.nw) nw=npage+50
   allocate(b(nw))
   allocate(egt(nwi))
   mfd=1
   mtd=451
   kmt1=0
   mat2=0
   mt2=0
   nl=0
   ! skip over energy group bounds on ngout
   call rdgout(ngout,matd,mfd,mtd,izero,izero,b,egt)
   if (mtd.gt.nwi)&
     call error('covcal','storage exceeded in egt.',' ')
   deallocate(egt)
   ! assign storage.
   allocate(flx(nunion))
   allocate(sig(nunion+1))
   allocate(cov(nunion))
   allocate(sig1(nunion+1))
   allocate(scr2(nunion+1))
   if (mfcov.eq.34) then
      allocate(alp1(nunion))
      allocate(alp2(nunion))
      ! (DLA, IAEA, 30 Nov 2026) lab mu-bar covariance accumulator
      if (allocated(covsum)) deallocate(covsum)
      allocate(covsum(nunion,nunion))
      covsum=0
      ! legord>1: union blocks (L,L1), L<=L1 (DLA, IAEA, 1 Dec 2026)
      if (nlab34.gt.0) then
         if (allocated(covl34)) deallocate(covl34)
         allocate(covl34(nunion,nunion,nlab34*(nlab34+1)/2))
         covl34=0
         ! il0=1 (DLA, IAEA, 1 Dec 2026)
         if (allocated(covz34)) deallocate(covz34)
         if (il0.ge.1) then
            allocate(covz34(nunion,nunion,nlab34))
            covz34=0
         endif
         z00m34=0
         nz034=0
      endif
   endif
   if (mfcov.eq.35) then
      namx=max(npage+6,ncovl)
   else
      ! modified (DLA, IAEA)
      namx=5000000
   endif
   allocate(scr(namx))
   mfd=3
   mtd=-1
   ! store flux array for later use
   call rdgout(ngout,matd,mfd,mtd,izero,izero,b,flx)
   nsc=0
   call rdsig(matd,izero,izero,izero,b,scr)
   ! mfcov=31: union-group sigma_f from the nu-bar records, for the
   ! weight sigma_f*phi of nu-bar (it was phi) (DLA, IAEA, 1 Dec 2026)
   if (mfcov.eq.31) then
      if (allocated(sfu31)) deallocate(sfu31)
      allocate(sfu31(nunion+1))
      sfu31=0
      do i=1,nga
         if (iga(i).eq.452.or.iga(i).eq.455.or.iga(i).eq.456) then
            irdnf=1
            call rdsig(matd,iga(i),izero,izero,b,sfu31)
            irdnf=0
            exit
         endif
      enddo
      sx=0
      do jg=1,nunion
         sx=max(sx,sfu31(jg))
      enddo
      if (sx.le.zero) call error('covcal','no sigma_f in the nu-bar'//&
        ' records',' ')
      if (allocated(wsf31)) deallocate(wsf31)
      allocate(wsf31(nunion))
      do jg=1,nunion
         wsf31(jg)=flx(jg)*sfu31(jg)
      enddo
      ! gendf and pendf: the weight inside the gendf groups from the
      ! pendf sigma_f (the gendf sigma_f is flat in each of its groups)
      if (igd31.eq.1.and.npend.ne.0) then
         allocate(f31(nunion),s31(nunion),v31(nunion))
         if (allocated(vnu31)) deallocate(vnu31)
         if (allocated(sfp31)) deallocate(sfp31)
         allocate(vnu31(nunion,3),sfp31(nunion))
         vnu31=0
         do i=1,nga
            k=0
            if (iga(i).eq.452) k=1
            if (iga(i).eq.455) k=2
            if (iga(i).eq.456) k=3
            if (k.eq.0) cycle
            call nuint(iga(i),f31,s31,v31)
            do jg=1,nunion
               vnu31(jg,k)=v31(jg)
               sfp31(jg)=s31(jg)
            enddo
         enddo
         do jg=1,nunion
            wsf31(jg)=sfp31(jg)
         enddo
         deallocate(f31,s31,v31)
         call mess('covcal','mfcov=31: group nu-bar from the gendf tape,',&
           'weight sigma_f*phi inside the groups from the pendf tape')
         call mess('covcal','the errorr weight function (iwt) and the'//&
           ' temperature',&
           'must be those of the groupr run that made the gendf tape')
      endif
   endif

   !--temporary patch for missing mf33
   if (mf33.eq.0.and.mfcov.eq.33) then
      go to 1000
   endif

   !--if the total cross section is absent, estimate the
   !--fine-group fluxes in the sub-threshold energy region
   !--by assuming dn/de is constant
   ! modified (DLA, IAEA, 3 Dec 2026): with the pendf averages (grpav)
   ! the missing fluxes are the integrals of the weight function (the
   ! constant dn/de gave E_th/E times the flux below a threshold, e.g.
   ! 1/2.5 at 30 eV for the U-235 mt51 of mfcov=34; only the printed
   ! fluxes were affected, sigma being 0 there); with a gendf tape the
   ! lanl estimate is kept (the gendf weight is not known here)
   if (mtd.eq.-2) then
      dne=small
      do is=1,nunion
         isrrr=nunion+1-is
         flux=flx(isrrr)
         de=un(1+isrrr)-un(isrrr)
         if (flux.ne.zero.and.de.ne.zero) then
            dne=flux/de
         else if (lgrpav) then
            flx(isrrr)=wtint(un(isrrr),un(1+isrrr))
         else
            flx(isrrr)=dne*de
         endif
      enddo
      mtd=-1
   endif
   kmtb=0

   !--loop over reactions in mfcov
   call findf(matd,mfcov,0,nendf)
  140 continue
   call contio(nendf,0,0,scr,nb,nw)
   if (math.lt.1) go to 700
   if (math.ne.matd) go to 700
   if (mth.eq.0) go to 140
   if (mfh.lt.mfcov) go to 140
   if (mfh.gt.mfcov) go to 700
   ! modified (DLA, IAEA, 1 Dec 2026): mf34 reaction mt34
   if (mfcov.eq.34 .and. mth.lt.mt34) then
      call tosend(nendf,0,0,scr)
      go to 140
   endif
   if (mfcov.eq.34 .and. mth.ne.mt34) go to 700
   if (iverf.eq.4) then
      nl=l2h
   else if (iverf.gt.4) then
      nl=n2h
   endif
   izap=0
   lfs40=0
   lfs1=0
   if (mfcov.eq.34) then
      nl=1
   else if (mfcov.eq.35) then
      nl=n1h
   else if (mfcov.eq.40) then
      ! modified (DLA, IAEA, 30 Nov 2026): ns subsections (final
      ! states), read at label 175 (n1h is ns, not the number of
      ! sub-subsections; the CONT of the second subsection was read as
      ! a sub-subsection).
      za=c1h
      awr=c2h
      nfs40=n1h
      ifs40=0
      nl=1
   endif

   ! ignore components of a lumped reaction
   if (nl.eq.0) go to 140

   if (iread.ne.1) go to 170
   do 150 i=1,nmt
   if (mth.eq.mts(i)) go to 170
  150 continue
   call tosend(nendf,0,0,scr)
   go to 140
  170 continue
   if (za.eq.zero) then
      za=c1h
      awr=c2h
   endif
   !--mf40: next subsection [QM QI IZAP LFS 0 NL] (DLA, IAEA, 30 Nov 2026)
  175 continue
   if (mfcov.eq.40) then
      call contio(nendf,0,0,scr,nb,nw)
      ifs40=ifs40+1
      izap=l1h
      lfs40=l2h
      nl=n2h
      if (izap.eq.0) then
         write(strng,'(''WARNING!  izap=0 for mf40, mt'',i3,&
                      &'' lfs'',i3,'' is nonstandard'')') mth,lfs40
         call mess('covcal',strng,'covr plot title will be ambiguous')
      endif
   endif
   nmts=nmts+1
   if (mts(nmts).ne.mth) call error('covcal',&
     'mfcov mt found not equal to input mt.',' ')
   if (mfcov.eq.40) then
      if (mzap(nmts).ne.izap.or.mlfs(nmts).ne.lfs40) call error('covcal',&
        'mf40 subsection not equal to the gridd one.',' ')
   endif
   if (mfcov.eq.34) then
      call contio(nendf,0,0,scr,nb,nw)
      mat2=l1h
      mt2=l2h
      ! mat1 = own material taken as mat1=0 (DLA, IAEA, 9 Dec 2026)
      if (mat2.eq.matd) mat2=0
      ! the scratch section holds one matrix, the (1,1) one (mt251),
      ! whatever legord (DLA, IAEA, 1 Dec 2026)
      nlg1=min(n1h,1)
      nlg2=min(n2h,1)
      nl=nlg1*(nlg2+1)/2
      b(1)=za
      b(2)=awr
      b(3)=nlg1
      b(4)=nlg2
      b(5)=nl
      b(6)=nunion
      nl=n1h*(n2h+1)/2
   else
      b(1)=za
      b(2)=awr
      b(3)=0
      ! mf40: lfs of the subsection in l1 (DLA, IAEA, 30 Nov 2026)
      if (mfcov.eq.40) b(3)=lfs40
      b(4)=nl
      b(5)=0
      ! mf40: reaction entry of the subsection in n1
      if (mfcov.eq.40) b(5)=nmts
      b(6)=nunion
   endif
   call contio(0,0,nscr1,b,nb,nw)
   mtl=mth
   if (mth.le.850.or.mth.gt.870) then
      if (mfcov.eq.35) then
         call rdchi(math,b,sig)
      else
         call rdsig(math,mth,izap,lfs40,b,sig)
         ! mfcov=31, gendf and pendf: nu-bar inside the gendf groups
         ! from mf1 (DLA, IAEA, 1 Dec 2026)
         if (mfcov.eq.31.and.igd31.eq.1.and.npend.ne.0.and.&
           (mth.eq.452.or.mth.eq.455.or.mth.eq.456)) call nu31(mth,sig)
      endif
   else
      call lumpxs(mtl,mtl,sig,sig1,b,scr2)
   endif

   !--loop over different covariance matrices for this reaction
   do 650 il=1,nl
   if (mfcov.eq.35) then
      mat1=0
      mt1=mth
      nc=0
      ni=1
   else
      call contio(nendf,0,0,scr,nb,nw)
      if (mfcov.eq.34.and.mth.eq.0) go to 660
      if (mfcov.eq.34) then
         mat1=mat2
         mt1=mt2
         ld=l1h
         ld1=l2h
         lctb=n1h  ! (DLA, IAEA, 30 Nov 2026)
         nc=0
         ni=n2h
      else
         mat1=l1h
         mt1=l2h
         ! mat1 = own material taken as mat1=0, as in gridd (DLA, IAEA,
         ! 9 Dec 2026)
         if (mat1.eq.matd) mat1=0
         nc=n1h
         ni=n2h
         ! mf40: final state of the second reaction (xlfs1)
         ! (DLA, IAEA, 30 Nov 2026)
         if (mfcov.eq.40) lfs1=nint(c2h)
      endif
      if (mt1.eq.0) call error('covcal','illegal mt1=0.',' ')
   endif
   if (ni.gt.locm) call error('covcal','storage exceeded in loc.',' ')
   iok=1
   if (mfcov.eq.40) then
      ! mf40: the second reaction is (mat1,mt1,xlfs1); the subsection
      ! itself when they are its own (several subsections of one mt
      ! may have the same lfs and different izap, e.g. IRDFF-II mt5);
      ! otherwise the first match, with a message if it is not unique
      ! (DLA, IAEA, 30 Nov 2026)
      if (mat1.eq.0.and.mt1.eq.mth.and.lfs1.eq.lfs40) then
         kmt1=nmts
         go to 220
      endif
      kmt1=0
      nmatch=0
      do i=1,nmt1
         if (mt1.eq.mts(i).and.mat1.eq.mats(i).and.mlfs(i).eq.lfs1) then
            nmatch=nmatch+1
            if (kmt1.eq.0) kmt1=i
         endif
      enddo
      if (nmatch.gt.1) then
         write(strng,'(''mt'',i4,'' lfs'',i3,'' with mt1'',i4,'' lfs1'',&
           &i3,'' is ambiguous'')') mth,lfs40,mt1,lfs1
         call mess('covcal',strng,'first subsection with mt1, lfs1 used')
      endif
      if (kmt1.gt.0) go to 220
      kmt1=nmt1
      go to 215
   endif
   do 210 i=1,nmt1
   kmt1=i
   if (mt1.eq.mts(i).and.mat1.eq.mats(i)) go to 220
  210 continue
  215 continue
   ! covariance matrix for mat1-mt1 is present in mfcov, but is
   ! not wanted by user.  flag this by setting iok=0, and later
   ! write a null matrix on the output file.
   iok=0
   ! (DLA, IAEA, 1 Dec 2026) message for the cross-material ones (e.g.
   ! FENDL-3.2 U-235 mf31/452 with mat1 = ENDF/B-V mat numbers)
   if (mat1.ne.0.and.mat1.ne.matd) then
      write(strng,'(''mt'',i4,'' with mat1'',i5,'' mt1'',i4,&
        &'' not requested'')') mth,mat1,mt1
      call mess('covcal',strng,'(iread=2, card 10): ignored')
   endif

   !--if necessary, redefine mat1 and mt1
  220 continue
   if (nas.eq.0) go to 230
   if (mat1.ne.-matb(1).or.mt1.ne.-mtb(1)) go to 230
   if (iok.eq.0) then
      write(strng,&
        '(''must request mat1='',i3,'' and mt1='',i3)') mat1,mt1
      call error('covcal',strng,'on card 10.')
   endif
   mat1=matc(1)
   mt1=mtc(1)
   kmtb=kmt1

   !--read in all sub-subsections for this matrix.
  230 continue
   li=0
   l=1
   if (nc.gt.0) then
      lty=0
      do ic=1,nc
         if (iverf.gt.4) call contio(nendf,0,0,scr(l),nb,nw)
         if (iverf.gt.4) lty=l2h
         call listio(nendf,0,0,scr(l),nb,nw)
         do while (nb.ne.0)
            call moreio(nendf,0,0,scr(l),nb,nw)
         enddo
         if (iok.ne.0) then
            if (mfcov.eq.34) then
               ! modified (DLA, IAEA, 30 Nov 2026)
               if (ld.gt.lmxp.or.ld1.gt.lmxp) cycle
            endif
            if (lty.gt.0.and.lty.lt.4) call stand(li,l,loc,lty,scr)
         endif
      enddo
   endif
   if (ni.eq.0.and.li.eq.0) go to 600
   if (ni.gt.0) go to 285
   ni=li
   go to 320
  285 continue
   ltyi=0
   ni=ni+li
  290 continue
   li=li+1
   loc(li)=l
   call listio(nendf,0,0,scr(l),nb,nw)
   np=n1h
   if (l2h.eq.6) scr(l+2)=(n1h-1)/n2h
   scr(l+4)=ltyi
   l=l+nw
   do while (nb.ne.0)
      if (l.gt.namx) call error('covcal',&
        'storage exceeded in scr.','see namx.')
      call moreio(nendf,0,0,scr(l),nb,nw)
      l=l+nw
   enddo
   locli=loc(li)+5
   if (mfcov.eq.35) then
      ! modified (DLA, IAEA, 1 Dec 2026): the zero-sum test (and its
      ! messages) only for the subsection that is output (ifissp)
      if (il.eq.ifissp) then
         call sumchk(scr(loc(li)))
         call covbin(scr(loc(li)),1)
      else
         call covbin(scr(loc(li)),0)
      endif
   endif
   do i=1,np
      scr(i+locli)=sigfig(scr(i+locli),ndig,0)
   enddo
   if (li.lt.ni) go to 290
  320 continue
   if (iok.eq.0) go to 600
   if (mfcov.eq.34) then
      ! modified (DLA, IAEA, 30 Nov 2026): all the l,l1>=1
      ! sub-subsections in the frame of the (1,1) one contribute to
      ! the lab mu-bar covariance (cm: c_l=U_1l*a_l, l<=lmx34; lab:
      ! (1,1) only); l=0 blocks (mf33-mf34 cross terms) not processed.
      if (ld.eq.1.and.ld1.eq.1) ifoundmf34=1
      if (lctb.eq.0) then
         lctb=lct4
         if (lctb.ne.1) lctb=2
      endif
      if ((ld.eq.0.or.ld1.eq.0).and.il0.eq.0) then
         n0blk=n0blk+1
         go to 650
      endif
      ! il0=1: the l=0 blocks of the frame of (1,1) are processed
      ! ((0,0): only checked) (DLA, IAEA, 1 Dec 2026)
      if (ld.eq.0.or.ld1.eq.0) then
         if (ld1.gt.lmx34.or.lctb.ne.lfr34) then
            nskblk=nskblk+1
            if (lctb.ne.lfr34) nsk034=nsk034+1  ! (DLA, IAEA, 3 Dec 2026)
            go to 650
         endif
         nz034=nz034+1
         go to 829
      endif
      if (ld.gt.lmx34.or.ld1.gt.lmx34.or.lctb.ne.lfr34) then
         nskblk=nskblk+1
         go to 650
      endif
      nusblk=nusblk+1
   endif
  829 continue

   !--retrieve sigma for mt1, either from ngout or sig.
   if (kmt1.ne.nmts) then
      if (mfcov.eq.40) then
         ! (DLA, IAEA, 30 Nov 2026)
         call rdsig(mat1,mt1,mzap(kmt1),mlfs(kmt1),b,sig1)
      else if (mt1.lt.851.or.mt1.gt.870) then
         call rdsig(mat1,mt1,izero,izero,b,sig1)
         if (mfcov.eq.31.and.igd31.eq.1.and.npend.ne.0.and.mat1.eq.0.and.&
           (mt1.eq.452.or.mt1.eq.455.or.mt1.eq.456)) call nu31(mt1,sig1)
      else
         call lumpxs(mt1,mtl,sig,sig1,b,scr2)
      endif
   else
      do jg=1,nunion
         sig1(jg)=sig(jg)
      enddo
   endif

   if (mfcov.eq.34) then
      call rdlgnd(nscr4,matd,mth,ld,b,alp1)
      call rdlgnd(nscr4,matd,mt1,ld1,b,alp2)
      ! legord>1: cov(jh) is the relative covariance R(jg,jh) of the
      ! sub-subsection; the coefficients are applied when accumulated
      ! (DLA, IAEA, 1 Dec 2026)
      if (nlab34.gt.0) then
         do jg=1,nunion
            alp1(jg)=1
            alp2(jg)=1
         enddo
      endif
   endif

   !--generate covariance matrix using specified laws.
   do 570 jg=1,nunion
   eg=un(jg)
   do 520 jh=1,nunion
   ehr=un(jh)
   cov(jh)=0
   do 510 i=1,ni
   loci=loc(i)
   lt=nint(scr(loci+2))
   lb=nint(scr(loci+3))
   ltyi=nint(scr(loci+4))
   np=nint(scr(loci+5))
   if (mfcov.eq.34.and.&
     (lb.lt.0.or.lb.eq.3.or.lb.eq.4.or.lb.eq.7.or.lb.gt.8)) then
      write(strng,'(''unpermitted for lb='',i2)') lb
      call error('covcal',strng,'in mf=34.')
   else if (mfcov.eq.35.and.lb.ne.7) then
      write(strng,'("unpermitted for lb=",i2)') lb
      call error('covcal',strng,'in mf=35.')
   endif
   ! (DLA, IAEA, 1 Dec 2026) legord>1 is coded for the relative lb=1,
   ! 2, 5 and 6 (all the mf34 data of the evaluated libraries are
   ! lb=5 or 6); lb=0 and 8 (absolute) would need the coefficients
   ! U_lk without a_k
   if (mfcov.eq.34.and.nlab34.gt.0.and.(lb.eq.0.or.lb.eq.8)) then
      write(strng,'(''mf34 lb='',i2,'' with legord>1'')') lb
      call error('covcal',strng,'not coded (only lb=1,2,5,6)')
   endif
   if (ltyi.eq.0) go to 345
   if (ltyi.lt.1.or.ltyi.gt.3.or.&
     scr(loci).le.0..or.scr(loci+1).le.scr(loci))&
     call error('covcal','data in scr(loci) is illegal.',' ')
   if (ltyi.eq.3) go to 340
   ! for lty = 1 and 2, apply energy window to mt groups
   if (eg.lt.scr(loci).or.eg.ge.scr(loci+1)) go to 510
   if (ltyi.eq.2) go to 345
   ! for lty = 1 and 3, apply energy window to mt1 groups
  340 continue
   if (ehr.lt.scr(loci).or.ehr.ge.scr(loci+1)) go to 510
   go to 346
   ! if necessary, apply ety energy window to mt1 groups
  345 continue
   if (nas.eq.0) go to 346
   if (matb(1).ge.0) go to 346
   if (mat1.ne.matc(1).or.mt1.ne.mtc(1)) go to 346
   if (ehr.lt.ety1.or.ehr.ge.ety2) go to 510
  346 continue
   if (lb.eq.7.or.lb.gt.8) then
      if (mfcov.eq.35.and.lb.eq.7) go to 347
      write(strng,'(''not coded for lb='',i2)') lb
      call error('covcal',strng,' ')
   endif
   if (lb.lt.3.and.lt.gt.0) then
      write(strng,'(''lb='',i2,'' when lt='',i2)') lb,lt
      call error('covcal',strng,' ')
   endif
  347 continue
   locip4=loci+4
   locip6=loci+6
   nk1=np-1
   if (lb.ne.8) go to 880

   !--separate treatment for lb=8
   if (jh.ne.jg) go to 510
   k=0
  860 continue
   k=k+1
   k2=k*2
   if (eg.ge.scr(locip4+k2).and.eg.lt.scr(locip6+k2)) go to 870
   if (k.lt.nk1) go to 860
   go to 510
   ! assume flux is constant within a union group
  870 continue
   xcv=(scr(locip6+k2)-scr(locip4+k2))/(un(1+jg)-un(jg))
   cov(jh)=cov(jh)+scr(loci+5+k2)*xcv
   go to 510
  880 if (lb.ne.7) go to 800

   !--separate treatment for lb=7 (mf=35)
   k=0
  890 continue
   k=k+1
   if (eg.ge.scr(locip6+k-1).and.eg.lt.scr(locip6+k)) go to 900
   if (k.lt.nk1) go to 890
   go to 510
  900 continue
   l=0
  910 continue
   l=l+1
   if (ehr.ge.scr(locip6+l-1).and.ehr.lt.scr(locip6+l)) go to 920
   if (l.lt.nk1) go to 910
   go to 510
  920 continue
   if (l.ge.k) then
      ifloc=locip6+nk1*np/2-(np-k+1)*(np-k)/2+l-k
   else
      ifloc=locip6+nk1*np/2-(np-l+1)*(np-l)/2+k-l
   endif
   cov(jh)=cov(jh)+scr(ifloc+np)
   go to 510
  800 continue
   if (lb.ne.6) go to 850

   !--separate treatment for lb=6
   k=0
  810 continue
   k=k+1
   if (eg.ge.scr(locip6+k-1).and.eg.lt.scr(locip6+k)) go to 820
   if (k.lt.nk1) go to 810
   go to 510
  820 continue
   locnec=locip6+np
   nl1=lt-1
   l=0
  830 continue
   l=l+1
   if (ehr.ge.scr(locnec+l-1).and.ehr.lt.scr(locnec+l)) go to 840
   if (l.lt.nl1) go to 830
   go to 510
  840 continue
   ifloc=locnec+lt+(k-1)*nl1+l-1
   if (mfcov.eq.34) then
      cov(jh)=cov(jh)+scr(ifloc)*alp1(jg)*alp2(jh)
   else
      cov(jh)=cov(jh)+scr(ifloc)*sig(jg)*sig1(jh)
   endif
   go to 510
  850 continue
   if (lb.ne.5) go to 410

   !--separate treatment for lb=5.
   k=0
  350 continue
   k=k+1
   if (eg.ge.scr(locip6+k-1).and.eg.lt.scr(locip6+k)) go to 360
   if (k.lt.nk1) go to 350
   go to 510
  360 continue
   l=0
  370 continue
   l=l+1
   if (ehr.ge.scr(locip6+l-1).and.ehr.lt.scr(locip6+l)) go to 380
   if (l.lt.nk1) go to 370
   go to 510
  380 continue
   if (lt.eq.1) go to 390
   ifloc=locip6+(k-1)*nk1+l-1
   go to 400
  390 continue
   ifloc=locip6+nk1*np/2-(np-l+1)*(np-l)/2+k-l
   if (l.ge.k) ifloc=locip6+nk1*np/2-(np-k+1)*(np-k)/2+l-k
  400 continue
   if (mfcov.eq.34) then
      cov(jh)=cov(jh)+scr(ifloc+np)*alp1(jg)*alp2(jh)
   else
      cov(jh)=cov(jh)+scr(ifloc+np)*sig(jg)*sig1(jh)
   endif
   go to 510

   !--integrated treatment for lb=0 thru lb=4.
  410 continue
   nlt=lt
   nk=np-nlt
   nk1=nk-1
   nlt1=nlt-1
   k=0
  420 continue
   k=k+1
   k2=k*2
   if (eg.lt.scr(locip4+k2).or.eg.ge.scr(locip6+k2)) go to 430
   if (lb.eq.2.or.lb.eq.3) go to 440
   if (ehr.ge.scr(locip4+k2).and.ehr.lt.scr(locip6+k2)) go to 490
   go to 510
  430 continue
   if (k.lt.nk1) go to 420
   go to 510
  440 continue
   if (lb.gt.2) go to 450
   locl=loci
   lend=nk1
   go to 460
  450 continue
   locl=loci+nk*2
   lend=nlt1
  460 continue
   loclp4=locl+4
   loclp6=locl+6
   l=0
  470 continue
   l=l+1
   l2=l*2
   if (ehr.ge.scr(loclp4+l2).and.ehr.lt.scr(loclp6+l2)) go to 480
   if (l.lt.lend) go to 470
   go to 510
  480 continue
   if (lb.ne.4) go to 486
   m=0
  482 continue
   m=m+1
   m2=m*2
   if (eg.ge.scr(loclp4+m2).and.ehr.lt.scr(loclp6+m2)) go to 484
   if (m.lt.lend) go to 482
   go to 510
  484 continue
   if (mfcov.eq.34) then
      cov(jh)=cov(jh)+scr(loci+5+k2)*scr(locl+5+m2)*scr(locl+5+l2)&
        *alp1(jg)*alp2(jh)
   else
      cov(jh)=cov(jh)+scr(loci+5+k2)*scr(locl+5+m2)*scr(locl+5+l2)&
        *sig(jg)*sig1(jh)
   endif
   go to 510
  486 continue
   if (mfcov.eq.34) then
      cov(jh)=cov(jh)+scr(loci+5+k2)*scr(locl+5+l2)*alp1(jg)*alp2(jh)
   else
      cov(jh)=cov(jh)+scr(loci+5+k2)*scr(locl+5+l2)*sig(jg)*sig1(jh)
   endif
   go to 510
  490 continue
   if (lb.eq.4) go to 450
   if (lb.eq.0) go to 500
   if (mfcov.eq.34) then
      cov(jh)=cov(jh)+scr(loci+5+k2)*alp1(jg)*alp2(jh)
   else
      cov(jh)=cov(jh)+scr(loci+5+k2)*sig(jg)*sig1(jh)
   endif
   go to 510
  500 continue
   cov(jh)=cov(jh)+scr(loci+5+k2)
  510 continue
  520 continue

   !--mf34: accumulate cov_lab (DLA, IAEA, 30 Nov 2026).  cov(jh) is
   !--cov(a_ld(jg),a_ld1(jh)) times U_1ld*U_1ld1; for ld.ne.ld1 the
   !--symmetric term cov(a_ld1(jg'),a_ld(jh')) is added transposed.
   if (mfcov.eq.34.and.nlab34.eq.0) then
      do ih=1,nunion
         covsum(ih,jg)=covsum(ih,jg)+cov(ih)
         if (ld.ne.ld1) covsum(jg,ih)=covsum(jg,ih)+cov(ih)
      enddo
      go to 570
   endif
   !--legord>1 (DLA, IAEA, 1 Dec 2026): cov(ih) = R_k,k1(jg,ih) of the
   !--sub-subsection (k,k1)=(ld,ld1); with b_L(u) = sum_k c(L,k,u)
   !--eps_k(u) (clab34; L=1 gives mt251 as above):
   !--  cov(b_L(jg),b_L1(ih)) += c(L,k,jg) c(L1,k1,ih) R
   !--and for k.ne.k1 the transposed term
   !--  cov(b_L(ih),b_L1(jg)) += c(L,k1,ih) c(L1,k,jg) R,
   !--stored as covl34(column,row,block), blocks L<=L1.
   !--il0=1: (0,k1) gives cov(a_0(jg),b_L1(ih)) += c(L1,k1,ih) R, the
   !--magnitude a_0 (relative) being the same in both frames; (0,0) is
   !--only checked (null by convention) (DLA, IAEA, 1 Dec 2026)
   if (mfcov.eq.34.and.(ld.eq.0.or.ld1.eq.0)) then
      do ih=1,nunion
         if (cov(ih).eq.zero) cycle
         if (ld1.eq.0) then
            if (abs(cov(ih)).gt.z00m34) z00m34=abs(cov(ih))
         else
            do lx1=1,nlab34
               covz34(ih,jg,lx1)=covz34(ih,jg,lx1)+&
                 clab34(lx1,ld1,ih)*cov(ih)
            enddo
         endif
      enddo
      go to 570
   endif
   if (mfcov.eq.34) then
      do ih=1,nunion
         if (cov(ih).eq.zero) cycle
         covsum(ih,jg)=covsum(ih,jg)+&
           clab34(1,ld,jg)*clab34(1,ld1,ih)*cov(ih)
         if (ld.ne.ld1) covsum(jg,ih)=covsum(jg,ih)+&
           clab34(1,ld1,ih)*clab34(1,ld,jg)*cov(ih)
         ib=0
         do lx=1,nlab34
            do lx1=lx,nlab34
               ib=ib+1
               covl34(ih,jg,ib)=covl34(ih,jg,ib)+&
                 clab34(lx,ld,jg)*clab34(lx1,ld1,ih)*cov(ih)
               if (ld.ne.ld1) covl34(jg,ih,ib)=covl34(jg,ih,ib)+&
                 clab34(lx,ld1,ih)*clab34(lx1,ld,jg)*cov(ih)
            enddo
         enddo
      enddo
      go to 570
   endif

   !--write one row of the covariance matrix on scratch tape.
   jgend=0
   do ih=1,nunion
      if (cov(ih).ne.zero) jgend=ih
   enddo
   if (jgend.gt.0) go to 540
   if (jg.lt.nunion) go to 570
   jgend=1
  540 continue
   mfh=mfcov
   math=matd
   mth=mts(nmts)
   if (mfcov.eq.34) then
      b(1)=ld
      b(2)=ld1
   else
      b(1)=0
      b(2)=0
      ! mf40: entry of the second reaction in c1, xlfs1 in c2
      ! (DLA, IAEA, 30 Nov 2026)
      if (mfcov.eq.40) then
         b(1)=kmt1
         b(2)=lfs1
      endif
   endif
   b(3)=mat1
   b(4)=mt1
   b(5)=jgend
   b(6)=jg
   ibase=6
   ic=ibase
   do ij=1,jgend
      ic=ic+1
      if (mfcov.eq.34) then
         b(ic)=cov(ij)*(sig(jg)*flx(jg))*(sig1(ij)*flx(ij))
      else if (mfcov.eq.31) then
         ! weight sigma_f*phi (DLA, IAEA, 1 Dec 2026)
         b(ic)=cov(ij)*wsf31(jg)*wsf31(ij)
      else if (mfcov.eq.35) then
         ! mf35: weights = union group widths (DLA, IAEA, 7 Dec 2026).
         ! cov is the covariance of the spectrum density (covbin), so
         ! the covariance of the probabilities of two user groups is
         ! the sum of cov*dE*dE' over their union groups (exact).  The
         ! flux weights (of the incident neutron) gave the same only
         ! when each user group is within one gendf group (colaps flux
         ! constant per eV); with gendf groups finer than the user
         ! groups the zero-sum test failed (2.6e-2) and the standard
         ! deviations changed up to 4 %.
         b(ic)=cov(ij)*(un(jg+1)-un(jg))*(un(ij+1)-un(ij))
      else
         b(ic)=cov(ij)*flx(jg)*flx(ij)
      endif
      if ((ic-ibase).ge.npage.or.ij.eq.jgend) then
         if (ibase.ne.0) then
            call listio(0,0,nscr1,b,nb,ic)
            ibase=0
            ic=0
         else
            call moreio(0,0,nscr1,b,nb,ic)
            ic=0
         endif
      endif
   enddo
  570 continue
   go to 650

   !--write a null covariance matrix on scratch tape.
  600 continue
   mth=mts(nmts)
   math=matd
   mfh=mfcov
   b(1)=0
   b(2)=0
   if (mfcov.eq.40) b(2)=lfs1  ! (DLA, IAEA, 30 Nov 2026)
   b(3)=mat1
   b(4)=mt1
   b(5)=1
   b(6)=nunion
   b(7)=0
   nw=7
   call listio(0,0,nscr1,b,nb,nw)

   !--close loop over subsections of mfcov
  650 continue
  660 continue
   !--mf34: write the lab mu-bar covariance as the (1,1) matrix
   !--(DLA, IAEA, 30 Nov 2026)
   if (mfcov.eq.34.and.ifoundmf34.eq.1) then
      do jg=1,nunion
         jgend=0
         do ih=1,nunion
            if (covsum(ih,jg).ne.zero) jgend=ih
         enddo
         if (jgend.eq.0.and.jg.lt.nunion) cycle
         if (jgend.eq.0) jgend=1
         mfh=mfcov
         math=matd
         mth=mts(nmts)
         b(1)=1
         b(2)=1
         b(3)=mat1
         b(4)=mt1
         b(5)=jgend
         b(6)=jg
         ibase=6
         ic=ibase
         do ij=1,jgend
            ic=ic+1
            if (npend.ne.0) then
               b(ic)=covsum(ij,jg)*wunion(jg)*wunion(ij)
            else
               b(ic)=covsum(ij,jg)*(sig(jg)*flx(jg))*(sig(ij)*flx(ij))
            endif
            if ((ic-ibase).ge.npage.or.ij.eq.jgend) then
               if (ibase.ne.0) then
                  call listio(0,0,nscr1,b,nb,ic)
                  ibase=0
                  ic=0
               else
                  call moreio(0,0,nscr1,b,nb,ic)
                  ic=0
               endif
            endif
         enddo
      enddo
      if (lfr34.eq.1) then
         write(nsyso,'(/'' mf34/mt'',i2.2,'' sub-subsections used for'',&
           &'' mt'',i3,'':'',i3,'' (lab, l=l1=1)'')') mt34,mto34,nusblk
      else
         write(nsyso,'(/'' mf34/mt'',i2.2,'' sub-subsections used for'',&
           &'' mt'',i3,'':'',i3,'' (cm, l,l1 = 1 to'',i3,'')'')')&
           mt34,mto34,nusblk,lmx34
      endif
      if (n0blk.gt.0) write(nsyso,'('' l=0 sub-subsections not'',&
        &'' processed (mf33-mf34 cross terms):'',i3)') n0blk
      ! (DLA, IAEA, 1 Dec 2026)
      if (nz034.gt.0) write(nsyso,'('' l=0 sub-subsections processed'',&
        &'' (il0=1, blocks (0,l) of mt'',i3,''):'',i3,&
        &''; largest |(0,0)| value'',1p,e10.3,'' (null by convention)'')')&
        mtl34,nz034,z00m34
      if (nskblk.gt.0.and.lfr34.eq.1) write(nsyso,'('' lab'',&
        &'' sub-subsections with l or l1 > 1 (not needed for'',&
        &'' mu-bar):'',i3)') nskblk
      if (nskblk.gt.0.and.lfr34.eq.2) write(nsyso,'('' sub-subsections'',&
        &'' ignored (other frame or l >'',i3,''):'',i3)') lmx34,nskblk
      ! (DLA, IAEA, 3 Dec 2026) l=0 blocks in another frame than (1,1)
      if (nsk034.gt.0) then
         write(strng,'(''mf34/mt'',i2.2,'':'',i3,'' l=0 blocks in'',&
           &'' another frame (lct)'')') mt34,nsk034
         call mess('covcal',strng,'than the (1,1) block: not processed,'//&
           ' cross terms incomplete')
      endif
   endif
   call asend(0,nscr1)
   ! mf40: next subsection, written as its own scratch section
   ! (DLA, IAEA, 30 Nov 2026)
   if (mfcov.eq.40.and.ifs40.lt.nfs40) go to 175

   !--check if we found the MF34 l,l1 sub-subsection
   if (mfcov.eq.34.and.ifoundmf34.eq.0) then
      write(strng,'(''no sub-subsection for l='',i2,'' and l1='',i2)') legord,ifissp
      call error('covcal',strng,'in mf=34.')
   endif

   !--close loop over sections of mfcov
   go to 140
  700 continue
   ! if necessary, redefine one mats(i)-mts(i) pair
   if (kmtb.gt.0) then
      mats(kmtb)=matc(1)
      mts(kmtb)=mtc(1)
   endif

   !--covcal is finished
  1000 continue
   call afend(0,nscr1)
   call amend(0,nscr1)
   call atend(0,nscr1)
   call timer(time)
   if (mf33.gt.0 .or. mfcov.ne.33) then
      write(nsyso,'(/&
        &'' covariances calculated for '',i2,'' reactions and '',&
        &i4,'' groups'',13x,f8.1,''s'')') nmts,nunion,time
      write(nsyse,'(/&
        &'' covariances calculated for '',i2,'' reactions and '',&
        &i4,'' groups'',13x,f8.1,''s'')') nmts,nunion,time
   endif
   deallocate(sig1)
   deallocate(scr2)
   deallocate(scr)
   if (mfcov.eq.34) then
      deallocate(alp1)
      deallocate(alp2)
      if (allocated(covsum)) deallocate(covsum)
   endif
   deallocate(b)
   ! call closz(nscr2)  !leave open for covout.

   return
   end subroutine covcal

   subroutine sumchk(covl)
   !--------------------------------------------------------------------
   ! compute row (or column) sums for the input covariance matrix and
   ! the multigroup spectrum integral using the covariance matrix
   ! energy grid.  Then perform the endf specified "zero-sum" rule
   ! test.  If necessary, correct the individual matrix elements per
   ! the endf manual (section 35.3 in the april, 2001 edition).
   !  covl(1:ncovl)  = mf35 list record (header, matrix energy grid
   !                   and the triangular covariance matrix elements).
   !--------------------------------------------------------------------
   use util ! provides error,mess
   use endf ! provides mth
   ! externals
   real(kr)::covl(*)
   ! internals
   character(60)::strng
   integer::isym,lb,ibase,ne,ne1,i,j,is,mtx
   real(kr)::sumt
   real(kr),dimension(:),allocatable::rcs,spc
   real(kr),parameter::stst=1.0e-5_kr
   real(kr),parameter::sml=1.0e-30_kr

   !--check for required symmetry and lb=7 flags
   isym=nint(covl(3))
   lb=nint(covl(4))
   if (isym.ne.1) call error('sumchk','endf file error',&
                             'mf35 matrix must be symmetric')
   if (lb.ne.7) call error('sumchk','endf file error',&
                           'mf35 matrix lb flag must be 7')
   ibase=6
   ne=nint(covl(ibase))
   if (ne.gt.ncove) call error('sumchk','ne, ncove mismatch',' ')
   ne1=ne-1

   !--reserve space for ne1 row (column) sums
   !--and ne1 spectrum integrals.
   allocate(rcs(ne1))
   allocate(spc(ne1))

   !--set pointer to matrix elements (a triangular matrix given in
   !--a vector array starting at cov(ibase+1).  also initialize the
   !--summation variables and then accumulate the sum over rows (or
   !--columns) and a cummulative sum of all matrix elements.
   ibase=ibase+ne
   do i=1,ne1
      rcs(i)=0
   enddo
   sumt=0
   do i=1,ne1
      do j=i,ne1
         ibase=ibase+1
         rcs(i)=rcs(i)+covl(ibase)
         sumt=sumt+covl(ibase)
         if (j.gt.i) then
            rcs(j)=rcs(j)+covl(ibase)
            sumt=sumt+covl(ibase)
         endif
      enddo
   enddo

   !--get multigroup spectrum integrals on the covariance matrix
   !--energy grid (needed for zero-sum rule test).
   ! modified (DLA, IAEA, 1 Dec 2026): spectrum at efmean (the one used
   ! for the relative covariances), not at the first incident energy
   ! of mf5 at or above e1 of the subsection
   mtx=mth
   call spcint(mtx,efmean,ne1,covl(7),spc)

   !--perform zero-sum test on the covariance matrix and apply
   !--correction if needed.
   ! modified (DLA, IAEA, 1 Dec 2026): |S_k|/Y_k (ENDF-102 eq. 35.1),
   ! all the ne1 rows; negative row sums and the last row were not
   ! tested, and Y_k=0 gave a division by zero
   is=0
   do i=1,ne1
      if (abs(rcs(i)).gt.stst*spc(i)) is=is+1
   enddo
   if (is.eq.0) then
      call mess('sumchk','zero-sum test passed',' ')
   else
      write(strng,'(''zero-sum test failed in'',i4,'' of'',i4,&
        &'' rows'')') is,ne1
      call mess('sumchk',strng,'applying normalization correction')
      ibase=ne+6
      do i=1,ne1
         do j=i,ne1
            ibase=ibase+1
            covl(ibase)=covl(ibase)-spc(i)*rcs(j)&
                                   -spc(j)*rcs(i)&
                                   +spc(i)*spc(j)*sumt
            if (abs(covl(ibase)).lt.sml) covl(ibase)=0
         enddo
      enddo
   endif

   !--release spc and rcs (they will be re-assigned, if
   !--necessary, upon the next entry into sumchk).
   deallocate(spc)
   deallocate(rcs)

   return

   end subroutine sumchk

   subroutine spcint(mtt,ein,ne1,eb,spc)
   !-------------------------------------------------------------------
   ! Integrate the normalized secondary energy distribution of
   ! reaction mtt (MF5, or MF6 when MF5 is absent) at the incident
   ! energy ein over the ne1 bins eb(1..ne1+1); the data are read from
   ! the copy of the material on nendf2.
   !
   ! Rewritten (DLA, IAEA, 1 Dec 2026): the lanl
   ! routine used the first incident energy at or above the lower limit
   ! of the covariance subsection instead of ein, read the MF5
   ! subsections k>1 from a wrong position (the incident energies of
   ! subsection k after the match were not skipped), and in the MF6
   ! branch took the items of the LIST records shifted by one with a
   ! wrong stride (only nep/(na+2) points) and only the first incident
   ! energy; MF6 LAW=7 was not coded.  No real evaluated file uses the
   ! MF5 NK>1 and MF6 LAW=1 branches (MF35 is given for MT18 with MF5
   ! LF=1, NK=1 in ENDF/B-VIII.1, JEFF-4.0, JENDL-5 and TENDL-2025);
   ! LAW=7 is used by FENDL-3.2 U-235 and U-238.  The ENDF-6 manual
   ! (ENDF-102, chapters 5, 6 and 35) and the endf-parserpy recipes
   ! were followed.
   !  - MF5: NK subsections LF=1, weighted with p_k(ein)
   !  - MF6: first subsection ZAP=1, JP=0, angle-integrated:
   !         LAW=1 f0(E') (ND discrete lines added to their bins);
   !         LAW=7 f(mu,E') integrated over mu (FENDL-3.2 U-235, U-238)
   !  - between incident energies: interpolation of the bin integrals
   !    with the TAB2 law (exact for INT=1,2)
   !-------------------------------------------------------------------
   use util ! provides error,mess
   use endf ! provides intega,terpa,terp1
   ! externals
   integer::mtt,ne1
   real(kr)::ein,eb(ne1+1),spc(ne1)
   ! internals
   character(60)::strng
   integer,parameter::nnw=500000
   integer::mf56,nk,k,lf,nb,nw,ib,ne,nr2,ie,i,j,is,int2
   integer::ip,ir,idis,mats,mfs,mtsv,jp,izap,law,lep,nd,na,nep,nwl,jx
   integer::ndone
   real(kr)::pe,enext,el,eh,y,ep
   real(kr),dimension(:),allocatable::scr3,sl,sh,sa,sb,s7
   integer,dimension(:),allocatable::nbt2,jnt2,nbtm,jntm
   integer::nrm,nmu,imu,intm
   real(kr)::amu,amul

   mats=math
   mfs=mfh
   mtsv=mth
   allocate(scr3(nnw))
   allocate(sl(ne1),sh(ne1),sa(ne1),sb(ne1),s7(ne1))
   spc=0
   law=0
   ib=1
   nd=0
   na=0
   nep=0

   !--find mf5 (first) or mf6 for mtt on nendf2
   call repoz(nendf2)
   call tpidio(nendf2,0,0,scr3,nb,nw)
   mf56=0
   do
      call contio(nendf2,0,0,scr3,nb,nw)
      if (math.eq.-1) exit
      if (math.le.0.or.mth.eq.0) cycle
      if (mfh.gt.6) exit
      if ((mfh.eq.5.or.mfh.eq.6).and.mth.eq.mtt) then
         mf56=mfh
         exit
      endif
      call tosend(nendf2,0,0,scr3)
   enddo
   if (mf56.eq.0) then
      write(strng,'(''no mf5 or mf6 spectrum for mt='',i3)') mtt
      call error('spcint',strng,' ')
   endif
   nk=n1h
   jp=l1h
   if (mf56.eq.6) then
      if (jp.ne.0) call error('spcint',&
        'mf6 with jp>0 refers to the mf5 spectrum,','which is absent')
      nk=1
   endif

   !--loop over subsections (mf6: the first one, neutrons)
   do k=1,nk
      call tab1io(nendf2,0,0,scr3,nb,nw)
      is=1
      do while (nb.ne.0)
         is=is+nw
         if (is.gt.nnw) call error('spcint','storage exceeded',' ')
         call moreio(nendf2,0,0,scr3(is),nb,nw)
      enddo
      if (mf56.eq.5) then
         lf=nint(scr3(4))
         if (lf.ne.1) then
            write(strng,'(''not coded for mf5 lf='',i2)') lf
            call error('spcint',strng,' ')
         endif
         ! fractional probability p_k(ein)
         ip=2
         ir=1
         call terpa(pe,ein,enext,idis,scr3,ip,ir)
         if (nk.eq.1) pe=1
      else
         izap=nint(scr3(1))
         law=nint(scr3(4))
         if (izap.ne.1.or.(law.ne.1.and.law.ne.7)) then
            write(strng,'(''mf6 mt='',i3,'': first subsection zap='',i6,&
              &'' law='',i3)') mtt,izap,law
            call error('spcint',strng,'only zap=1, law=1 or 7 is coded')
         endif
         pe=1
      endif
      ! tab2 with the incident energies
      call tab2io(nendf2,0,0,scr3,nb,nw)
      lep=nint(scr3(4))
      nr2=nint(scr3(5))
      ne=nint(scr3(6))
      if (allocated(nbt2)) deallocate(nbt2,jnt2)
      allocate(nbt2(nr2),jnt2(nr2))
      do i=1,nr2
         nbt2(i)=nint(scr3(5+2*i))
         jnt2(i)=nint(scr3(6+2*i))
      enddo
      ndone=0
      eh=0
      do ie=1,ne
         el=eh
         sl=sh
         if (mf56.eq.5) then
            call tab1io(nendf2,0,0,scr3,nb,nw)
            is=1
            do while (nb.ne.0)
               is=is+nw
               if (is.gt.nnw) call error('spcint','storage exceeded',' ')
               call moreio(nendf2,0,0,scr3(is),nb,nw)
            enddo
            eh=scr3(2)
         else if (law.eq.7) then
            ! law=7: f(mu,E') in NMU tab1 records; bin integrals of each
            ! cosine integrated over mu with the interpolation law of
            ! the cosine tab2 (DLA, IAEA, 1 Dec 2026)
            call tab2io(nendf2,0,0,scr3,nb,nw)
            eh=scr3(2)
            nrm=nint(scr3(5))
            nmu=nint(scr3(6))
            if (allocated(nbtm)) deallocate(nbtm,jntm)
            allocate(nbtm(nrm),jntm(nrm))
            do i=1,nrm
               nbtm(i)=nint(scr3(5+2*i))
               jntm(i)=nint(scr3(6+2*i))
            enddo
            s7=0
            amul=0
            do imu=1,nmu
               call tab1io(nendf2,0,0,scr3,nb,nw)
               is=1
               do while (nb.ne.0)
                  is=is+nw
                  if (is.gt.nnw) call error('spcint','storage exceeded',' ')
                  call moreio(nendf2,0,0,scr3(is),nb,nw)
               enddo
               amu=scr3(2)
               sb=0
               ip=2
               ir=1
               do i=1,ne1
                  call intega(sb(i),eb(i),eb(i+1),scr3,ip,ir)
               enddo
               if (imu.gt.1) then
                  intm=jntm(nrm)
                  do i=nrm,1,-1
                     if (imu.le.nbtm(i)) intm=jntm(i)
                  enddo
                  do i=1,ne1
                     s7(i)=s7(i)+gral(amul,sa(i),amu,sb(i),amul,amu,intm)
                  enddo
               endif
               amul=amu
               sa=sb
            enddo
         else
            ! list record -> tab1 at scr3(ib) (continuum, law lep)
            call listio(nendf2,0,0,scr3,nb,nw)
            is=1
            do while (nb.ne.0)
               is=is+nw
               if (is.gt.nnw/2) call error('spcint','storage exceeded',' ')
               call moreio(nendf2,0,0,scr3(is),nb,nw)
            enddo
            eh=scr3(2)
            nd=nint(scr3(3))
            na=nint(scr3(4))
            nwl=nint(scr3(5))
            nep=nint(scr3(6))
            ib=nwl+7
            if (ib+8+2*nep.gt.nnw) call error('spcint','storage exceeded',' ')
            scr3(ib:ib+3)=0
            scr3(ib+4)=1
            scr3(ib+5)=nep-nd
            scr3(ib+6)=nep-nd
            scr3(ib+7)=lep
            jx=ib+7
            do j=nd+1,nep
               jx=jx+2
               scr3(jx-1)=scr3(6+(j-1)*(na+2)+1)
               scr3(jx)=scr3(6+(j-1)*(na+2)+2)
            enddo
         endif
         ! bin integrals of this incident energy
         if (ndone.eq.0) then
            sh=0
            if (mf56.eq.5) then
               ip=2
               ir=1
               do i=1,ne1
                  call intega(sh(i),eb(i),eb(i+1),scr3,ip,ir)
               enddo
            else if (law.eq.7) then
               sh=s7
            else
               if (nep-nd.gt.1) then
                  ip=2
                  ir=1
                  do i=1,ne1
                     call intega(sh(i),eb(i),eb(i+1),scr3(ib),ip,ir)
                  enddo
               endif
               do j=1,nd
                  ep=scr3(6+(j-1)*(na+2)+1)
                  do i=1,ne1
                     if (ep.ge.eb(i).and.ep.lt.eb(i+1)) then
                        sh(i)=sh(i)+scr3(6+(j-1)*(na+2)+2)
                        exit
                     endif
                  enddo
               enddo
            endif
            ! interpolate in the incident energy
            if (ie.eq.1.and.ein.le.eh) then
               spc=spc+pe*sh
               ndone=1
            else if (ie.gt.1.and.ein.le.eh) then
               int2=jnt2(nr2)
               do i=nr2,1,-1
                  if (ie.le.nbt2(i)) int2=jnt2(i)
               enddo
               do i=1,ne1
                  call terp1(el,sl(i),eh,sh(i),ein,y,int2)
                  spc(i)=spc(i)+pe*y
               enddo
               ndone=1
            else if (ie.eq.ne) then
               spc=spc+pe*sh
               ndone=1
            endif
         endif
      enddo
   enddo

   deallocate(scr3,sl,sh,sa,sb,s7)
   if (allocated(nbt2)) deallocate(nbt2,jnt2)
   if (allocated(nbtm)) deallocate(nbtm,jntm)
   math=mats
   mfh=mfs
   mth=mtsv
   return
   end subroutine spcint

   subroutine covbin(covl,iprt)
   !---------------------------------------------------------------
   ! errorj works with absolute covariances of the probability
   ! distribution function while the endf-6 format specifies
   ! covariances of the bin probabilities. Divide covariances
   ! by the bin width.
   !  - this routine modeled after covbin in chmf35 by A.Trkov.
   ! iprt=0: no message (subsection not output) (DLA, IAEA, 1 Dec 2026)
   !---------------------------------------------------------------
   use util ! provides mess
   ! externals
   real(kr)::covl(*)
   integer::iprt
   ! internals
   character(60)::strng
   integer::ibase,ng,midx,i,j
   real(kr)::dei,dej

   if (iprt.ne.0) then
      write(strng,&
        '(''converting mf35 convariance data to errorj format'')')
      call mess('covbin',strng,' ')
   endif
   ibase=6
   ng=nint(covl(6))-1
   midx=ibase+ng+1
   do i=1,ng
      dei=covl(ibase+i+1)-covl(ibase+i)
      do j=i,ng
         dej=covl(ibase+j+1)-covl(ibase+j)
         midx=midx+1
         covl(midx)=covl(midx)/(dei*dej)
     enddo
   enddo

   return
   end subroutine covbin

   subroutine rdsig(mat,mt,izap,lfs,b,sig)
   !--------------------------------------------------------------------
   ! Read cross sections from ngout tape using subroutine rdgout,
   ! re-initializing that subroutine for each new value of mat.
   ! izap and lfs identify an mf10 production cross section (mf40);
   ! izap=0 for the mf3 cross sections.  They were not passed to
   ! rdgout, so the first gendf section with that mt was taken
   ! (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::mat,mt,izap,lfs
   real(kr)::b(*),sig(*)
   ! internals
   integer::matd,mfrd,matlst,matrd,mtrd,mfri,mtri,izero
   save matd,mfrd,matlst

   izero=0
   if (mt.eq.0) then
      matd=mat
      mfrd=3
      matlst=10000
   else
      matrd=mat
      if (mat.eq.0) matrd=matd
      mtrd=mt
      if (mat.ne.matlst) then
         mfri=1
         mtri=451
         call rdgout(ngout,matrd,mfri,mtri,izero,izero,b,sig)
         matlst=mat
      endif
      call rdgout(ngout,matrd,mfrd,mtrd,izap,lfs,b,sig)
   endif

   return
   end subroutine rdsig

   subroutine rdgout(ngout,matd,mfd,mti,izap,lfs,b,sig)
   !--------------------------------------------------------------------
   ! Find the desired information from a groupr-type output tape.
   ! The flag mti=-1 is used to retrieve flux from mt=1 records.
   ! izap,lfs (mf40): groupr writes a production cross section (mf10)
   ! as an mf3 section with the mt of the reaction and izam in c2:
   ! zzzaaa.sss (card 9a), za*10+lfs (mfd=1zzzaaam..4zzzaaam and auto
   ! mode) or -1 (fission).  izap=0: the first section with this mt.
   ! (DLA, IAEA, 30 Nov 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz,error
   use endf ! provides endf routines and variables
   ! externals
   integer::ngout,matd,mfd,mti,izap,lfs
   real(kr)::b(*),sig(*)
   ! internals
   integer::mtd,nb,nwds,nz,ntw,ngtp1,ibase,isave
   integer::i,is,nl,jg,if,ib,nwds2,ibn,mtlast,ngt,iz
   integer::mtsig0(100)
   integer::mtsig=0
   character(60)::strng,strng2
   logical::zok
   real(kr),parameter::small=2.e-4_kr
   real(kr),parameter::thous=1000
   save mtlast,ngt,iz

   mtd=iabs(mti)
   if (mfd.gt.1) go to 200
   do i=1,100
      mtsig0(i)=0
   end do

   !--copy rest of this mat to a scratch file.
   call repoz(nscr2)
   call repoz(ngout)
   call tpidio(ngout,0,0,b,nb,nwds)
  100 continue
   call contio(ngout,0,0,b,nb,nwds)
   if (math.eq.matd) go to 120
   if (math.ne.-1) go to 110
   write(strng,'(''mat'',i4,'' not found.'')') matd
   call error('rdgout',strng,' ')
  110 continue
   call tomend(ngout,0,0,b)
   go to 100
  120 continue
   if (mfh.ne.mfd.or.mth.ne.mtd) then
      write(strng,'(''mf'',i2,'' mt'',i3,'' not found.'')') mfd,mtd
      call error('rdgout',strng,' ')
   endif
   nz=l2h
   ntw=n2h
   call listio(ngout,0,0,b,nb,nwds)
   ngt=l1h
   ngtp1=ngt+1
   ibase=ntw+nz+6
   isave=0
   do i=1,ngtp1
      isave=isave+1
      sig(i)=b(ibase+isave)
      if (nb.gt.0.and.ibase+isave.ge.nwds) then
         call moreio(ngout,0,0,b,nb,nwds)
         ibase=0
         isave=0
      endif
   enddo
   mti=ngt
   iz=1
   nsc=0
   call tofend(ngout,0,0,b)
   ! copy rest of material to scratch tape
   call contio(ngout,0,nscr2,b,nb,nwds)
   call tomend(ngout,0,nscr2,b)
   call atend(0,nscr2)
   mtlast=1000
   return

   !--retrieve desired cross section or flux.
   !--construct mt=3 from total minus elastic
  200 continue
   if (mtd.le.mtlast) call repoz(nscr2)
   if (mtd.eq.3) call repoz(nscr2)
   mtlast=mtd
   if (mtd.eq.3) mtd=1
   do is=1,ngt
      sig(is)=0
   enddo
  210 continue
   call contio(nscr2,0,0,b,nb,nwds)
   if (math.lt.1) then
      if (mti.ne.-2) then
         if (mtsig.gt.0) then
            do i=1,mtsig
               if (mtd.eq.mtsig0(i)) go to 212
            enddo
            mtsig=mtsig+1
            mtsig0(mtsig)=mtd
         else
            mtsig0(1)=mtd
            mtsig=1
         endif
         if (izap.ne.0) then
            ! (DLA, IAEA, 30 Nov 2026)
            write(strng,'(''mt'',i3,'' izap'',i7,'' lfs'',i3,&
              &'' not found on the gendf tape'')') mtd,izap,lfs
            if (izap.eq.-1) then
               write(strng2,'(''request it in groupr (card 9): 40000000'',&
                 &i4)') mtd
            else
               write(strng2,'(''request it in groupr (card 9a): 10'',&
                 &i4,i7,i3)') mtd,izap,lfs
            endif
            call error('rdgout',strng,strng2)
         endif
         write(strng,'(''mf'',i2,'' mt'',i3,'' not found.'')') mfd,mtd
         call mess('rdgout',strng,'calculation continued with sigma=0')
  212    continue
      endif
      call repoz(nscr2)
      return
   endif
   if (mfh.eq.0.or.mth.eq.0) go to 210
   ! (DLA, IAEA, 30 Nov 2026)
   zok=.false.
   if (izap.eq.0) then
      ! as before: the first section with this mt (the internal grpav
      ! tape does not write c2=0)
      zok=.true.
   else if (izap.eq.-1) then
      zok=abs(c2h+1).lt.small
   else
      zok=abs(c2h-(izap+lfs/thous)).lt.small
      if (lfs.lt.10.and.abs(c2h-(10*izap+lfs)).lt.small) zok=.true.
   endif
   if (mfh.eq.mfd.and.mth.eq.mtd.and.zok) then
      c2gend=c2h
      go to 230
   endif
   if (mfh.eq.mfd.and.mth.gt.mtd.and.mti.lt.0) go to 220
   call tosend(nscr2,0,0,b)
   go to 210

   !--if the total cross-section is absent, construct the
   !--flux vector as the union of the fluxes
   !--from all partials present
  220 continue
   mti=-2
   mtd=mth
  230 continue
   nl=l1h
   nz=l2h
  240 continue
   call listio(nscr2,0,0,b,nb,nwds)
   jg=n2h
   if=1+nl*(iz-1)
   is=nl*nz+1+nl*(iz-1)
   ib=is
   if (mti.lt.0) ib=if
   ! irdnf=1: the word after nu-bar, sigma_f of the nu-bar records
   ! (DLA, IAEA, 1 Dec 2026)
   if (irdnf.eq.1) ib=ib+1
   if ((ib+6).gt.nwds) go to 250
   if (mtd.eq.1.or.mtlast.ne.3) sig(jg)=b(ib+6)
   if (mtd.eq.2.and.mtlast.eq.3) sig(jg)=sig(jg)-b(ib+6)
   go to 270
  250 continue
   if (nb.eq.0) call error('rdgout',&
     'bad index for b equivalent to sig(ig).',' ')
   call moreio(nscr2,0,0,b,nb,nwds2)
   ibn=ib+6-nwds
   if (ibn.le.nwds2) go to 260
   nwds=nwds+nwds2
   go to 250
  260 continue
   if (mtd.eq.1.or.mtlast.ne.3) sig(jg)=b(ibn)
   if (mtd.eq.2.and.mtlast.eq.3) sig(jg)=sig(jg)-b(ibn)
  270 continue
   do while (nb.ne.0)
      call moreio(nscr2,0,0,b,nb,nwds)
   enddo
   if (jg.lt.ngt) go to 240
   if (mti.eq.-2) go to 210
   if (mtlast.eq.3.and.mtd.eq.2) mtd=3
   ! flux from mt1 (mti=-1): groups without an mt1 record have no flux
   ! (gendf records only where the cross section is not zero).  Taken
   ! from the other mf3 sections of the tape (same flux in all of them).
   ! A file without mf3 (IRDFF-II Zn: mf10 productions only, mt1 of
   ! reconr only in the last group) gave a zero flux and zero mf40
   ! productions (DLA, IAEA, 7 Dec 2026).
   if (mti.eq.-1.and.mtd.eq.1) call fillfx(mfd,ngt,b,sig)
   if (mtlast.ne.3.or.mtd.eq.3) return
   mtd=2
   go to 210
   end subroutine rdgout

   subroutine fillfx(mfd,ngt,b,flx)
   !--------------------------------------------------------------------
   ! Fill the groups of the flux vector read from mt1 (rdgout) that
   ! have no mt1 record with the flux of the other mf3 sections of the
   ! scratch gendf tape (first section that has the group).
   ! (DLA, IAEA, 7 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::mfd,ngt
   real(kr)::b(*),flx(*)
   ! internals
   integer::i,nzero,nfill,nb,nwds,jg,ifx
   character(60)::strng

   !--groups without flux
   nzero=0
   do i=1,ngt
      if (flx(i).eq.0) nzero=nzero+1
   enddo
   if (nzero.eq.0) return

   !--loop over the sections of the scratch tape
   nfill=0
   call repoz(nscr2)
   do
      call contio(nscr2,0,0,b,nb,nwds)
      ! end of the material
      if (math.lt.1) exit
      ! send and fend records
      if (mfh.eq.0.or.mth.eq.0) cycle
      ! other files and mt1 itself
      if (mfh.ne.mfd.or.mth.eq.1) then
         call tosend(nscr2,0,0,b)
         cycle
      endif
      ! flux (first word of each group record, first sigma-zero)
      jg=0
      do while (jg.lt.ngt)
         call listio(nscr2,0,0,b,nb,nwds)
         jg=n2h
         ifx=1
         if (jg.ge.1.and.jg.le.ngt.and.ifx+6.le.nwds) then
            if (flx(jg).eq.0.and.b(ifx+6).ne.0) then
               flx(jg)=b(ifx+6)
               nfill=nfill+1
            endif
         endif
         do while (nb.ne.0)
            call moreio(nscr2,0,0,b,nb,nwds)
         enddo
      enddo
   enddo
   call repoz(nscr2)
   if (nfill.gt.0) then
      write(strng,'(i6,'' groups without mt1 record'')') nfill
      call mess('rdgout',strng,'flux taken from the other mf3 sections')
   endif
   return
   end subroutine fillfx

   subroutine stand(li,l,loc,lty,scr)
   !--------------------------------------------------------------------
   ! Read and store the appropriate data from nstan.
   !--------------------------------------------------------------------
   use util ! provides sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::li,l,loc(*),lty
   real(kr)::scr(*)
   ! internals
   integer::matstd,mtstd,i,nb,nw,nc,ni,ic,ii,np,locli,idone

   elr=sigfig(c1h,ndig,0)
   ehr=sigfig(c2h,ndig,0)
   matstd=l1h
   mtstd=l2h

   !--redefine standard if necessary
   if (nas.gt.0) then
      idone=0
      i=0
      do while (i.lt.nas.and.idone.eq.0)
         i=i+1
         if (matstd.eq.matb(i).and.mtstd.eq.mtb(i)) then
            matstd=matc(i)
            mtstd=mtc(i)
            idone=1
         endif
      enddo
   endif
   call findf(matstd,mfcov,mtstd,nstan)
   call contio(nstan,0,0,scr(l),nb,nw)

   !--first subsection is the one we want
   call contio(nstan,0,0,scr(l),nb,nw)
   nc=n1h
   ni=n2h

   !--skip over nc sub-subsections
   if (nc.ne.0) then
      do ic=1,nc
         call contio(nstan,0,0,scr(l),nb,nw)
         call listio(nstan,0,0,scr(l),nb,nw)
         do while (nb.ne.0)
            call moreio(nstan,0,0,scr(l),nb,nw)
         enddo
      enddo
   endif

   !--loop over ni sub-subsections
   do ii=1,ni
      call listio(nstan,0,0,scr(l),nb,nw)
      li=li+1
      loc(li)=l
      scr(l)=elr
      scr(1+l)=ehr
      if (l2h.eq.6) scr(l+2)=int((n1h-1)/n2h)
      scr(l+4)=lty
      np=n1h
      l=l+nw
      do while (nb.ne.0)
         call moreio(nstan,0,0,scr(l),nb,nw)
         l=l+nw
      enddo
      locli=loc(li)+5
      do i=1,np
         scr(i+locli)=sigfig(scr(i+locli),ndig,0)
      enddo
   enddo
   return
   end subroutine stand

   subroutine resprx(nwscr,a)
   !--------------------------------------------------------------------
   ! prepare tables containing the resonance-parameter contributions
   ! to coarse-group covariances.
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides error,openz,repoz,closz
   use samm ! provides desammy
   use mainio ! provides nsyso
   ! externals
   integer::nwscr
   real(kr)::a(nwscr)
   ! internals
   integer::indx
   integer::nb,nw,nngn,ig,ner
   ! nro is not declared here: the module variable is set below and is used
   ! later by rpxsamm (call rdsammy).  A local nro hid it, so rpxsamm passed
   ! an undefined value (DLA, IAEA, 13 Oct 2026).
   integer::ip1,ip2,i,iest,ieed,iscr,jscr,mls,n1m32
   integer,parameter::mxlru2=100
   real(kr)::za,awr,ee
   real(kr)::amur(3,mxlru2)
   character(60)::strng1,strng2
   real(kr),parameter::zero=0  ! (DLA, IAEA, 3 Dec 2026)

   !--initialize
   nresg=0
   ifresr=0
   ifunrs=0
   nscr6=0
   indx=0
   iscr=1
   if (mfcov.eq.33.and.mf32.ne.0) then
      call repoz(nendf)
      call tpidio(nendf,0,0,a(iscr),nb,nw)
      nngn=ngn*(ngn+1)/2
      do ig=1,nngn
         cff(ig)=0
         cee(ig)=0
         cgg(ig)=0
         ctt(ig)=0
         uff(ig)=0
         ugg(ig)=0
         uee(ig)=0
         utt(ig)=0
      enddo
      nngn=ngn*ngn
      do ig=1,nngn
         cfg(ig)=0
         cef(ig)=0
         ceg(ig)=0
         ufg(ig)=0
         uef(ig)=0
         ueg(ig)=0
      enddo
      nscr6=16
      if (nendf.lt.0) nscr6=-nscr6
      call openz(nscr6,1)
      call repoz(nscr6)
      call rdumrd2(matd,nendf,nscr6,a(iscr),amur,mxlru2,nwscr)
      call repoz(nscr6)

      !--sig_g(tempin)/sig_g(tlow) for the errorj method (DLA, IAEA,
      !  1 Dec 2026), see rpx32t
      if (allocated(fct32)) deallocate(fct32)
      if (allocated(fcm32)) deallocate(fcm32)
      allocate(fct32(4,ngn))
      allocate(fcm32(nmt,ngn))
      fct32=1
      fcm32=1
      ! (DLA, IAEA, 2 Dec 2026) no 0 K scaling with ndop>0
      if (ndop.eq.0) then
         call rpx32t
      else
         write(nsyso,'(/'' mf32: sensitivities doppler broadened to'',&
           &'' tempin='',1p,e10.3,'' K (ndop='',i3,'', npg='',i4,'')'')')&
           tempin,ndop,npg
         dgr_n=0
         dopt_ok=.false.
      endif

      !--start reading the covariance files
      call findf(matd,32,151,nendf)
      call contio(nendf,0,0,a(iscr),nb,nw)
      za=c1h
      awr=c2h
      awr32=awr
      nis=n1h
   endif

   !--loop over isotopes
   do isrr=1,nis
      call contio(nendf,0,0,a(iscr),nb,nw)
      abn=c2h
      lfw=l2h
      ner=n1h

      !--loop over energy ranges
      do ier=1,ner
         indx=indx+1
         write (*,'(/'' Energy range : '',i5,''/'',i5)') ier, ner
         call contio(nendf,0,0,a(iscr),nb,nw)
         elr=c1h
         ehr=c2h
         ehg=ehr
         elg=elr
         ip1=0
         ip2=0
         do i=2,ngn+1
            ee=egn(i)
            if (ip1.eq.0.and.ee.gt.elr) then
               ip1=1
               elg=egn(i-1)
               iest=i-1
            endif
            if (ip2.eq.0.and.ee.ge.ehr) then
               ip2=1
               ehg=egn(i)
               ieed=i-1
            endif
         enddo
         if (elg.ge.ehr) ieed=0
         lru=l1h
         lrf=l2h
         nro=n1h
         naps=n2h
         if (lru.eq.1.and.lrf.ge.1.and.lrf.le.3) go to 130
         if (lru.eq.1.and.lrf.ge.1.and.lrf.le.7) go to 130
         if (lru.eq.2.and.lrf.ge.1.and.lrf.le.2) go to 130
            write(strng2,'(''lrf='',i4,''  lru='',i4)') lrf,lru
            call error('resprx',&
              'illegal or no coding data structure in mf32',strng2)
  130    continue
         if (nro.ne.0) then
            write(strng2,'(''nro='',i4)') nro
            call error('resprx',&
              'illegal or unrecognized data structure in mf32',strng2)
         endif
         if (lrf.eq.7.and.isammy.eq.0) call error('resprx',&
            'cannot handle lrf=7 RML resonance representation',&
            'with isammy=0')
         call contio(nendf,0,0,a(iscr),nb,nw)
         spi=c1h
         spifac=1/(2*spi+1)
         ap=c2h
         lcomp=l2h
         n1m32=n1h
         if (lrf.ne.7.and.lru.eq.2) then
            nls=nlspepi(indx)
            if (n1h.gt.nls) then
               call error('resprx',&
                          'mf2/mf32 l-state mis-match',&
                          'probable evaluation file error')
            else if (n1h.lt.nls) then
               write(strng1,'(''mf2 nls='',i1,'', but mf32 nls='',i1)')&
                                           nls,                   n1h
               call mess('resprx',strng1,&
                         'continue with partial urr covariance data')
               nls=n1h
            endif
         else if (lrf.ne.7) then
            ! modified (DLA, IAEA, 3 Dec 2026): resolved range.  nls is
            ! taken from mf2 (the l-groups of the parameters perturbed and
            ! of the scattering radii); the n1 field of this mf32 record is
            ! only checked.  ENDF-6 gives n1=nls for lcomp=0,1 and n1=0 for
            ! lcomp=2, but evaluations put nls for lcomp=2 (JEFF-4.0,
            ! FENDL-3.2, TENDL-2025) or 0 for lcomp=1 (JEFF-4.0 Hf-174..180,
            ! Cs-135, JENDL-5 Pu-239), and n1>nls(mf2) occurs (FENDL-3.2
            ! Lu-175,176, Re-185,187, Pt-190..198).  Before, n1>nls stopped
            ! errorr and n1<nls gave nls=n1 (n1=0: the scattering radius
            ! uncertainties of the l-groups were lost), with a message on
            ! "partial urr" data.  For lcomp=0 n1 is still the number of
            ! l-blocks read from mf32.
            nls=nlspepi(indx)
            if (lcomp.eq.2) then
               if (n1h.ne.0) then
                  write(strng1,'(''mf32 n1='',i3,'' (mf2 nls='',i3,&
                    &'') should be 0 for lcomp=2'')') n1h,nls
                  call mess('resprx',strng1,'n1 ignored, mf2 nls used')
               endif
            else if (n1h.ne.nls) then
               write(strng1,'(''mf32 nls='',i3,'' differs from mf2 nls='',&
                 &i3)') n1h,nls
               if (lcomp.eq.0) then
                  call mess('resprx',strng1,&
                    'mf32 l-blocks read with the mf32 value')
                  nls=n1h
               else
                  call mess('resprx',strng1,'mf2 value used')
               endif
            endif
         else
            nls=n1h
         endif

         !--Scattering radius uncertainty processing.  May be no data,
         !  may be data on file, may be user data.
         isr=n2h
         ! (DLA, IAEA, 3 Dec 2026) dap3 reset for every range (values of a
         ! previous range or material were kept); dimension 10 (was 5,
         ! not checked; nls=5 found in TENDL-2025 Fe-58)
         dap3=0
         if (lrf.ne.7.and.lru.eq.1.and.nls.gt.size(dap3)) then
            write(strng1,'(''nls='',i3,'' exceeds the dap3 dimension '',&
              &i3)') nls,size(dap3)
            call error('resprx',strng1,' ')
         endif
         if (lrf.ne.7) then
            if (isr.eq.1) then
               jscr=iscr+6
               if (lrf.eq.1.or.lrf.eq.2) then
                  call contio(nendf,0,0,a(jscr),nb,nw)
                  if (isru.eq.0) then
                     dap=a(jscr+1)
                  else
                     dap=ap*dap
                  endif
                  do i=1,nls
                     dap3(i)=dap
                  enddo
               else if (lrf.eq.3) then
                  call listio(nendf,0,0,a(jscr),nb,nw)
                  if (isru.eq.0) then
                     mls=nint(a(jscr+4))
                     dap=a(jscr+6)
                  else
                     mls=1
                     dap=ap*dap
                  endif
                  if (mls.eq.1) then
                     do i=1,nls
                        dap3(i)=dap
                     enddo
                  else if (mls.gt.1.and.mls.eq.nls+1) then
                     do i=1,nls
                        dap3(i)=a(jscr+6+i)
                     enddo
                  else if (mls.gt.1.and.mls.lt.nls+1) then
                     do i=1,mls-1
                        dap3(i)=a(jscr+6+i)
                     enddo
                     do i=mls,nls
                        dap3(i)=dap
                     enddo
                  else
                     ! (DLA, IAEA, 3 Dec 2026) the three values are printed
                     write(strng1,'(''mls='',i3,'' inconsistent with mf2 '',&
                       &''nls='',i3,'' (mf32 n1='',i3,'')'')')mls,nls,n1m32
                     write(strng2,'(''will ignore scattering '',&
                                   &''radius uncertainty'')')
                     call mess('resprx',strng1,strng2)
                     isr=0
                     dap=0
                  endif
                  ! (DLA, IAEA, 3 Dec 2026) checks of the rules of ENDF-6
                  ! (32.2.2.2) for mls and the dapi.  dapi is taken for the
                  ! i-th l-group of mf2 (l=i-1 when the l-groups are given
                  ! as l=0,1,2,...), the only reading consistent with
                  ! mls<=nls+1
                  if (isr.ne.0.and.isru.eq.0.and.mls.gt.1) then
                     if (dap.eq.zero.and.mls.lt.nls+1) then
                        write(strng1,'(''dap=0 with mls='',i3,'' < nls+1='',&
                          &i3,'' (endf-6: mls=nls+1)'')') mls,nls+1
                        call mess('resprx',strng1,&
                          'l-groups without dapi have no radius unc.')
                     endif
                     do i=1,mls-1
                        if (a(jscr+6+i).eq.zero.and.dap.ne.zero) then
                           write(strng1,'(''dap'',i1,''=0 for l-group'',i3,&
                             &'' of mf2, while dap='',1p,e10.3)') i,i,dap
                           call mess('resprx',strng1,&
                             'no radius uncertainty for that l-group')
                        endif
                     enddo
                  endif
               else
                  write(strng1,'(''not ready for isr=1, lrf='',i1)') lrf
                  call error('resprx',strng1,' ')
               endif
            else if (isr.eq.0.and.isru.ne.0) then
               isr=1
               dap=ap*dap
               if (nls.gt.0) then
                  do i=1,nls
                     dap3(i)=dap
                  enddo
               endif
            else if (isr.ne.0) then
               write(strng1,*) 'illegal isr',isr
               call error('resprx',strng1,' ')
            endif
            ! (DLA, IAEA, 3 Dec 2026) dap and all dapi zero: nothing to do
            if (isr.ne.0.and.dap.eq.zero.and.all(dap3.eq.zero)) then
               call mess('resprx','dap and all dapi are zero',&
                 'scattering radius uncertainty skipped')
               isr=0
            endif
            if (isr.ne.0.and.isru.ne.0) then
               write(strng1,'(''user override for scattering radius '',&
                             &''uncertainty'')')
               write(strng2,'(''use DAP ='',f6.3,''*AP for all L'')')dap/ap
               call mess('resprx',strng1,strng2)
            endif
         else if (lrf.eq.7.and.(isr.ne.0.or.isru.ne.0)) then
            call mess('resprx','scat. radius unc not ready for lrf=7',' ')
            ! modified (DLA, IAEA, 8 Dec 2026): for ISR > 0 the LIST of
            ! the scattering-radius uncertainties DAP follows the
            ! [0 0 IFG LCOMP NJS ISR] record (LCOMP=1 and 2; ENDF-6 manual
            ! and endf-parserpy recipe mf32).  It was not read, so the
            ! next records were misread.  It is now skipped (DAP not
            ! used for LRF=7).  No real files with LRF=7 and ISR > 0 are
            ! known (ENDF/B-VIII.0, VIII.1, JEFF-4.0, JENDL-5, FENDL-3.2d).
            if (isr.gt.0) then
               jscr=iscr+6
               call listio(nendf,0,0,a(jscr),nb,nw)
               do while (nb.ne.0)
                  call moreio(nendf,0,0,a(jscr),nb,nw)
               enddo
               call mess('resprx','lrf=7 dap list skipped',' ')
            endif
         endif

         lptr=iscr+6

         !--Unresolved
         if (lru.eq.2) then
            call rpxunr(a,amur,mxlru2,iest,ieed,nwscr)

         !--Resolved with sammy method
         else if (nmtres.gt.0) then
            call rpxsamm(nwscr,a,ier)

         !--Resolved with errorj method
         else
            if (lcomp.eq.0) then
               call rpxlc0(nwscr,a)
            else if (lcomp.eq.1.or.lcomp.eq.2) then
               call rpxlc12(nwscr,a,iest,ieed)
            endif
         endif

         !--close loops on isotope and energy range
      enddo
   enddo
   call closz(nscr6)

   return
   end subroutine resprx

   subroutine rpxsamm(nwscr,a,ier)
   !--------------------------------------------------------------------
   ! Resolved resonances with sammy method: lrf=3 or 7, lcomp=1 or 2.
   !--------------------------------------------------------------------
   use endf ! provides listio, moreio, intgio
   use util ! provides error
   use samm ! provides rdsammy
   use physics ! provides amassn,bk,pi
   use mainio
   ! externals
   integer::nwscr,ier
   real(kr)::a(nwscr)
   ! internals
   integer::jnow,nodes,nnn,nm,nx,nblk,noff,isrs
   integer::i1,i2,n1,n2,nn1,nn2,nn2p,n3,j,ig,ig2
   integer::l1,l2,l3,k2,k,nind,lbg,nn
   integer::nch,ip,ncoef,nresp
   integer::nsrs,nlrs,njsx,nparb,idis,lord
   integer::i,nb,nw
   integer::isrrr
   real(kr)::el,eh,spin,ap,awri,aw,fact,rat,frac
   real(kr)::e,enext,wt,wtl,elo,ehi,ee,eel,tmp,em
   integer,parameter::nodmax=30000
   real(kr),dimension(:),allocatable::enode
   integer,parameter::maxb=90000
   real(kr),dimension(:),allocatable::b

   real(kr),dimension(:),allocatable::sdev
   real(kr),dimension(:,:),allocatable::cov
   real(kr),dimension(:,:,:),allocatable::sens
   real(kr),dimension(:),allocatable::sigp,sigpn,sigpl
   real(kr),dimension(:,:),allocatable::siga,sigan,sigal
   real(kr),dimension(:,:),allocatable::sigx,sigxn,sigxl
   real(kr),dimension(:),allocatable::sflx
   real(kr),dimension(:,:),allocatable::sigs
   real(kr),dimension(:,:),allocatable::fs1,ftc  ! (DLA, IAEA, 2 Dec 2026)
   ! (DLA, IAEA, 2 Dec 2026) ndop>0
   integer::nfp,ifc,iok,g1n,g2n,g1l,g2l,g1m,g2m
   real(kr)::wtm,etmp,wm
   real(kr)::alp,sa,cw,x,wl,wn
   integer,dimension(:),allocatable::ifp
   real(kr),dimension(:),allocatable::fpe,fps,wgl,wgn
   real(kr),dimension(:,:),allocatable::dpl,dpn,dpm
   real(kr),dimension(:),allocatable::wgm
   real(kr)::time
   character(60)::strng1,strng2
   real(kr),parameter::eps=0.01e0_kr
   ! (DLA, IAEA, 3 Dec 2026) midpoint test of the parameter derivatives
   ! (see samok): tolerance, floor (relative to the cross section),
   ! smallest cross section tested, bisections per panel
   real(kr),parameter::epsd=0.01e0_kr,smind=1.e-4_kr,sigmin=1.e-10_kr
   real(kr),parameter::sming=1.e-2_kr
   integer,parameter::nbismx=60
   real(kr),dimension(:),allocatable::sdp
   integer::nbis,nbisw,nnfin
   ! (DLA, IAEA, 3 Dec 2026) richardson steps on the panels (see below)
   logical::needg,lev2
   integer::npan,nlev2,g1a,g2a,g1b,g2b
   real(kr)::c0,c1,c2,c3,c4,eq,wq1,wq3,wte,wa,wb
   real(kr),dimension(:),allocatable::sigq1,sigq3,spe,wga,wgb
   real(kr),dimension(:,:),allocatable::sigaq,sigxq1,sigxq3,sxe,dqa,dqb
   real(kr),parameter::epm=1.0e-7_kr
   integer,parameter::npgs=20  ! (DLA, IAEA, 2 Dec 2026)
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::ten=10

   allocate(enode(nodmax))
   allocate(b(maxb))
   enode=0.
   b=0.
   l3=1

   !--read in the resonance parameters for computing cross sections
   isrrr=1
   ier=1
   call rskiprp(nscr6,b,isrrr,ier,maxb)
   jnow=1
   call contio(nscr6,0,0,b(jnow),nb,nw)
   el=c1h
   enode(1)=sigfig(el,7,+1)
   eh=c2h
   enode(2)=sigfig(eh,7,-1)
   nodes=2
   lru=l1h
   lrf=l2h
   jnow=jnow+6
   call rdsammy(nscr6,ier,jnow,nro,naps,lrf,el,eh,&
     enode,nodes,nodmax,spin,ap,b,maxb)
   nresp=1
   call ppsammy(1,ncoef,nresp)

   !--read the parameter covariances
   if (lrf.ne.7.or.lcomp.ne.2) then
      allocate(sdev(nresp))
      allocate(cov(nresp,nresp))
   else
      allocate(sdev(2*nresp))
      allocate(cov(2*nresp,2*nresp))
   endif
   cov=0

   !--lrf=3 and lcomp=1
   if (lrf.eq.3.and.lcomp.eq.1) then
      l1=lptr
      call contio(nendf,0,0,a(l1),nb,nw)
      awri=c1h
      nsrs=n1h
      nlrs=n2h
      do i=1,nsrs
         l1=lptr
         call listio(nendf,0,0,a(l1),nb,nw)
         l1=l1+nw
         do while (nb.gt.0)
            if (l1.gt.nwscr) call error('rpxsamm','storage exceeded',' ')
            call moreio(nendf,0,0,a(l1),nb,nw)
            l1=l1+nw
         enddo
         mpar=nint(a(lptr+2))
         nrb=nint(a(lptr+5))
         nvs1=6*nrb
         npar=mpar*nrb
      enddo

   !--lrf=3 and lcomp=2
   else if (lrf.eq.3.and.lcomp.eq.2) then
      nrb=0
      nind=1
      lbg=lptr
      do nn=1,nls
         l1=lptr
         call listio(nendf,0,0,a(l1),nb,nw)
         l1=l1+nw
         do while (nb.gt.0)
            call moreio(nendf,0,0,a(l1),nb,nw)
            l1=l1+nw
         enddo
         if (l1.gt.nwscr) then
            write(strng2,'(''require='',i8,''  supply='',i8,&
              &'' for nwds given in s.covout'')') l1,nwscr
            call error('rpxsamm','storage exceeded',strng2)
         endif
         if (nn.eq.1) then
            awri=a(lptr)
            arat=awri/(awri+1)
            aw=amassn*awri
            ra=rc1*aw**third+rc2
            ral=ra
            apl=ap
         endif
         mpar=nint(a(lptr+2))
         nrb=nrb+nint(a(lptr+5))
         l3=lptr
         do n2=1,nint(a(lptr+5))
            l3=l3+12
            cov(nind,nind)=a(l3)
            cov(nind+1,nind+1)=a(l3+2)
            cov(nind+2,nind+2)=a(l3+3)
            nind=nind+3
         enddo
         l3=lbg+(nrb-nint(a(lptr+5))+1)*6
         l2=lptr+6
         do n2=1,nint(a(lptr+5))
            do n3=1,6
               a(l3+n3-1)=a(l2+n3-1)
            enddo
            l3=l3+6
            l2=l2+12
         enddo
         lptr=l1
      enddo
      call contio(nendf,0,0,a(l3),nb,nw)
      nx=l1h
      if (nx.eq.0) nx=2
      nnn=l2h
      nm=n1h
      do n2=1,nm
         nw=nx
         call intgio(nendf,0,0,a(l3),nb,nw)
         nn1=nint(a(l3))
         nn2=nint(a(l3+1))
         nn2p=nn2-1
         fact=2*10**nx
         do n3=3,nw
            nn2p=nn2p+1
            if (nn2p.ge.nn1) exit
            l2=l3-1+n3
            if (nint(a(l2)).gt.0) then
               cov(nn2p,nn1)=((2*a(l2)+1)/fact)*cov(nn2p,nn2p)*cov(nn1,nn1)
            else if (nint(a(l2)).lt.0) then
               cov(nn2p,nn1)=(-(-2*a(l2)+1)/fact)*cov(nn2p,nn2p)*cov(nn1,nn1)
            endif
            cov(nn1,nn2p)=cov(nn2p,nn1)
         enddo
      enddo

   !--lrf=7 and lcomp=1
   else if (lrf.eq.7.and.lcomp.eq.1) then
      call contio(nendf,0,0,a(lptr),nb,nw)
      nsrs=n1h
      nlrs=n2h
      ! modified (DLA, IAEA, 8 Dec 2026): loop over the NSRS short-range
      ! subsections (ENDF-6 manual and endf-parserpy recipe mf32,
      ! LRF=7 LCOMP=1); only the first was read.  The parameters are
      ! numbered in the order of the listing, so the covariance block
      ! of each subsection follows those of the previous ones.  No real
      ! files with NSRS > 1 are known (ENDF/B-VIII.1 Ca-40: NSRS=1).
      noff=0
      do isrs=1,nsrs
         call contio(nendf,0,0,a(lptr),nb,nw)
         njsx=l1h
         ! modified (DLA, IAEA, 30 Nov 2026): the njsx spin groups of the
         ! [0 0 NJSX 0 0 0] record; the loop ran over nls (NJS of the
         ! [0 0 IFG LCOMP NJS ISR] record): with NJS=0 (ENDF/B-VIII.1
         ! Ca-40) the first spin-group LIST was read as the covariance
         ! matrix (resonance parameters taken as covariances, MT800 SD
         ! ~1.8e7 %), and with NJS/=NJSX the lists were misread.
         do i=1,njsx
            l1=lptr
            call listio(nendf,0,0,a(l1),nb,nw)
            nch=l1h
            nrb=l2h
            nx=n2h
            do while (nb.ne.0)
               l1=l1+nw
               if (l1.gt.nwscr) call error('rpxsam','storage exceeded','in a')
               call moreio(nendf,0,0,a(l1),nb,nw)
            enddo
         enddo
         l1=lptr
         call listio(nendf,0,0,a(l1),nb,nw)
         nparb=n2h
         do while (nb.ne.0)
            l1=l1+nw
            if (l1.gt.nwscr) call error('rpxsam','storage exceeded','in a')
            call moreio(nendf,0,0,a(l1),nb,nw)
         enddo
         if (noff+nparb.gt.size(cov,1)) then
            write(strng2,'(''parameters='',i6,'' > '',i6)') noff+nparb,size(cov,1)
            call error('rpxsamm','lrf=7 lcomp=1 covariance order',strng2)
         endif
         l2=lptr+5
         do i1=1,nparb
            do i2=i1,nparb
               l2=l2+1
               cov(noff+i1,noff+i2)=a(l2)
               if (i1.ne.i2) cov(noff+i2,noff+i1)=cov(noff+i1,noff+i2)
            enddo
         enddo
         noff=noff+nparb
      enddo

   !--lrf=7 and lcomp=2
   else if (lrf.eq.7.and.lcomp.eq.2) then
      call listio(nendf,0,0,a,nb,nw)
      ip=0
      do i=1,nls
         l1=lptr
         call listio(nendf,0,0,a(l1),nb,nw)
         nch=n2h
         call listio(nendf,0,0,a(l1),nb,nw)
         ! modified (W. Haeck, NJOY2016 branch fix/sammy-derivatives,
         ! 27 Nov 2026): the loop over the standard deviations runs over
         ! the resonances (NRSA, l2h); with NX (n2h, two lines per
         ! resonance) twice the entries were read.
         nx=l2h
         do while (nb.ne.0)
            l1=l1+nw
            if (l1.gt.nwscr) call error('rpxsam','storage exceeded','in a')
            call moreio(nendf,0,0,a(l1),nb,nw)
         enddo

         !--extract the standard deviations (uncertainties)
         ! modified (DLA, IAEA, 8 Dec 2026): each resonance has the values
         ! ER, GAM(1..NCH) and then DER, DGAM(1..NCH), each set padded
         ! with zeros to full lines of 6, i.e. nblk=6*((NCH+6)/6) words
         ! (ENDF-6 manual and endf-parserpy recipe mf32, LRF=7 LCOMP=2).
         ! The stride was 12 words (nblk=6), right only for NCH <= 5.  No
         ! real files with NCH > 5 are known (ENDF/B-VIII.0, VIII.1,
         ! JEFF-4.0, JENDL-5, FENDL-3.2d: NCH <= 3).
         nblk=6*((nch+6)/6)
         do i1=1,nx
            do i2=1,1+nch
               ip=ip+1
               sdev(ip)=a(lptr+6+(i1-1)*2*nblk+nblk+i2-1)
            enddo
         enddo
      enddo
      npar=ip

      !--read the compact correlation matrix
      l3=lptr
      call contio(nendf,0,0,a(l3),nb,nw)
      nx=l1h
      !  (W. Haeck, NJOY2016 branch fix/sammy-derivatives, 27 Nov 2026)
      if (npar.ne.l2h) then
         call error('rpxsam','number of resonance parameters not equal to correlation matrix order',&
                    &'check the evaluation')
      endif
      if (nx.eq.0) nx=2
      nnn=l2h
      nm=n1h
      do i=1,npar
         cov(i,i)=1
      enddo
      do n2=1,nm
         nw=nx
         call intgio(nendf,0,0,a(l3),nb,nw)
         nn1=nint(a(l3))
         nn2=nint(a(l3+1))
         nn2p=nn2-1
         fact=2*ten**nx
         do n3=3,nw
            nn2p=nn2p+1
            if (nn2p.ge.nn1) exit
            l2=l3-1+n3
            if (nint(a(l2)).gt.0) then
               cov(nn2p,nn1)=((2*a(l2)+1)/fact)
            else if (nint(a(l2)).lt.0) then
               cov(nn2p,nn1)=(-(-2*a(l2)+1)/fact)
            endif
            cov(nn1,nn2p)=cov(nn2p,nn1)
         enddo
      enddo

      !--convert the correlation matrix to a covariance matrix
      do i=1,npar
         do j=1,npar
            cov(i,j)=cov(i,j)*sdev(i)*sdev(j)
         enddo
      enddo
   endif

   ! (DLA, IAEA, 3 Dec 2026) standard deviations of the parameters, used
   ! only to decide where the energy grid is refined (see samok)
   allocate(sdp(nresp))
   do n3=1,nresp
      sdp(n3)=sqrt(max(cov(n3,n3),zero))
   enddo
   nbisw=0
   nnfin=0
   npan=0
   nlev2=0

   !--calculate the group-wise sensitivities using sammy derivatives
   nnn=nmt
   if (nmtres+2.gt.nnn) nnn=nmtres+2
   allocate(sens(nmt,ngn,nresp))
   allocate(sigp(nnn))
   allocate(sigpn(nnn))
   allocate(sigpl(nnn))
   allocate(siga(ncoef,nmtres))
   allocate(sigan(ncoef,nmtres))
   allocate(sigal(ncoef,nmtres))
   allocate(sigx(nresp,nmtres))
   allocate(sigxn(nresp,nmtres))
   allocate(sigxl(nresp,nmtres))
   allocate(sigq1(nnn),sigq3(nnn),spe(nnn))
   allocate(sigaq(ncoef,nmtres))
   allocate(sigxq1(nresp,nmtres),sigxq3(nresp,nmtres),sxe(nresp,nmtres))
   allocate(sflx(ngn))
   allocate(sigs(ngn,nnn))
   e=0
   call egtwtf(e,enext,idis,lord,wtl)
   i2=1
   ! sigs has nnn=max(nmt,nmtres+2) columns and is accumulated for all nmt
   ! reactions below, so every column is zeroed.  The old loop zeroed only the
   ! first nmtres+2 columns; the others (e.g. MT102) started from whatever was
   ! left in memory, and the results depended on the modules and errorr runs
   ! done before in the same job (DLA, IAEA, 13 Oct 2026).
   do i1=1,ngn
      sflx(i1)=0
      do n1=1,nnn
         sigs(i1,n1)=0
      enddo
      do n1=1,nmt
         do n3=1,nresp
            sens(n1,i1,n3)=0
         enddo
      enddo
   enddo
   ! added (DLA, IAEA, 2 Dec 2026): ndop>0, doppler-broadened group
   ! sensitivities (see rpxgrd): one sweep of the resolved range with the
   ! adaptive grid of the 0 K loop below, plus points at -ndop..ndop
   ! doppler widths (step 1/4) around the group bounds and npg points
   ! per group; at each point the derivatives of the nmt reactions are
   ! added to every group g whose broadened weight W_g(E') reaches the
   ! point (trapezoid in E').  The 0 K loop below is not used.
   if (ndop.gt.0) then
      if (awr32.le.zero) call error('rpxsamm','awr not known',' ')
      alp=awr32/(bk*tempin)
      sa=1/sqrt(alp)
      cw=ndop*sa
      !--forced points inside the resolved range
      nfp=(ngn+1)*(8*ndop+1)+ngn*npg
      allocate(fpe(nfp),ifp(nfp),fps(nfp))
      nfp=0
      do i1=1,ngn+1
         do k=-4*ndop,4*ndop
            x=sqrt(egn(i1))+k*sa/4
            if (x.le.zero) cycle
            if (x*x.le.enode(1).or.x*x.ge.enode(nodes)) cycle
            nfp=nfp+1
            fpe(nfp)=x*x
         enddo
      enddo
      do i1=1,ngn
         elo=max(egn(i1),enode(1))
         ehi=min(egn(i1+1),enode(nodes))
         if (ehi.le.elo) cycle
         do k=1,npg-1
            nfp=nfp+1
            fpe(nfp)=elo*(ehi/elo)**(real(k,kr)/npg)
         enddo
      enddo
      call dgsort(fpe,nfp,ifp)
      do k=1,nfp
         fps(k)=fpe(ifp(k))
      enddo
      !--group fluxes (trapezoid, 10*npg points per group)
      do i1=1,ngn
         sflx(i1)=0
         elo=egn(i1)
         ehi=egn(i1+1)
         wtl=dopwt(elo)
         eel=elo
         do k=1,10*npg
            ee=elo*(ehi/elo)**(real(k,kr)/(10*npg))
            wt=dopwt(ee)
            sflx(i1)=sflx(i1)+(ee-eel)*(wt+wtl)/2
            eel=ee
            wtl=wt
         enddo
      enddo
      allocate(dpl(nmt,nresp),dpn(nmt,nresp),dpm(nmt,nresp))
      allocate(wgl(ngn),wgn(ngn),wgm(ngn))
      allocate(dqa(nmt,nresp),dqb(nmt,nresp),wga(ngn),wgb(ngn))
      !--first point
      ee=enode(1)
      call cssammy(ee,sigp,siga,sigx,mmtres,nmtres,ncoef,nresp,ier)
      call samdp(ee,sigx,dpn)
      call dopwg(ee,alp,sa,cw,wgn,g1n,g2n)
      ! below the resolved range, when it starts at the bottom of the
      ! tape (<=1e-4 eV), the derivative is continued as 1/v to E'=0, as
      ! broadr does with the cross sections
      if (enode(1).le.1.e-4_kr) then
         do k=80,1,-1
            e=enode(1)*1.2e0_kr**(-k)
            wgl=0
            call dopwg(e,alp,sa,cw,wgl,g1l,g2l)
            eel=enode(1)*1.2e0_kr**(-k-1)
            if (k.eq.80) eel=e
            do ig=g1l,g2l
               if (wgl(ig).eq.zero) cycle
               do n3=1,nresp
                  do n1=1,nmt
                     sens(n1,ig,n3)=sens(n1,ig,n3)+wgl(ig)*dpn(n1,n3)*&
                       sqrt(enode(1)/e)*(enode(1)*1.2e0_kr**(-k+1)-eel)/2
                  enddo
               enddo
            enddo
         enddo
         ! lower half-interval of the first point
         do ig=g1n,g2n
            do n3=1,nresp
               do n1=1,nmt
                  sens(n1,ig,n3)=sens(n1,ig,n3)+wgn(ig)*dpn(n1,n3)*&
                    (enode(1)-enode(1)/1.2e0_kr)/2
               enddo
            enddo
         enddo
      endif
      i2=1
      ifc=1
      do while (ee.lt.enode(nodes))
         eel=ee
         dpl=dpn
         wgl=wgn
         g1l=g1n
         g2l=g2n
         do n1=1,nmtres+2
            sigpl(n1)=sigp(n1)
         enddo
         sigxl=sigx
         nbis=0
         !--next energy: 1 %, next node, next forced point
         enext=min((1+eps)*ee,enode(nodes))
         do while (enode(i2).le.ee.and.i2.lt.nodes)
            i2=i2+1
         enddo
         if (enode(i2).gt.ee.and.enode(i2).lt.enext) enext=enode(i2)
         do while (ifc.le.nfp)
            if (fps(ifc).gt.ee*(1+1.e-12_kr)) exit
            ifc=ifc+1
         enddo
         if (ifc.le.nfp) then
            if (fps(ifc).lt.enext) enext=fps(ifc)
         endif
         ee=enext
         do
            call cssammy(ee,sigp,siga,sigx,mmtres,nmtres,ncoef,nresp,ier)
            e=(ee+eel)/2
            call cssammy(e,sigpn,sigan,sigxn,mmtres,nmtres,ncoef,nresp,ier)
            iok=1
            needg=.false.
            if (ee-eel.gt.1.e-9_kr*ee) then
               do n1=1,nmtres+2
                  if (abs(sigpn(n1)-(sigp(n1)+sigpl(n1))/2).gt.&
                    eps*sigpn(n1)+epm) iok=0
               enddo
               ! (DLA, IAEA, 3 Dec 2026) and the parameter derivatives
               if (iok.eq.1) then
                  if (.not.samok(sigxl,sigxn,sigx,sigpn)) then
                     if (nbis.lt.nbismx) then
                        iok=0
                        nbis=nbis+1
                     else
                        nbisw=nbisw+1
                     endif
                  endif
               endif
            endif
            if (iok.eq.1) exit
            ee=e
         enddo
         call samdp(ee,sigx,dpn)
         call dopwg(ee,alp,sa,cw,wgn,g1n,g2n)
         call samdp(e,sigxn,dpm)
         call dopwg(e,alp,sa,cw,wgm,g1m,g2m)
         ! (DLA, IAEA, 3 Dec 2026) W_g*derivative on (eel,ee): trapezoid
         ! with one richardson step (simpson, with the midpoint of the
         ! test), and a second step (weights 7,32,12,32,7 /90) with the
         ! quarter points on the panels marked by samok (needg)
         npan=npan+1
         lev2=needg
         g1a=g1m
         g2a=g1m-1
         g1b=g1m
         g2b=g1m-1
         if (lev2) then
            nlev2=nlev2+1
            eq=(eel+e)/2
            call cssammy(eq,sigq1,sigaq,sigxq1,mmtres,nmtres,ncoef,nresp,ier)
            call samdp(eq,sigxq1,dqa)
            call dopwg(eq,alp,sa,cw,wga,g1a,g2a)
            eq=(e+ee)/2
            call cssammy(eq,sigq3,sigaq,sigxq3,mmtres,nmtres,ncoef,nresp,ier)
            call samdp(eq,sigxq3,dqb)
            call dopwg(eq,alp,sa,cw,wgb,g1b,g2b)
            c0=7/90._kr
            c1=32/90._kr
            c2=12/90._kr
            c3=32/90._kr
            c4=7/90._kr
         else
            c0=1/6._kr
            c1=0
            c2=4/6._kr
            c3=0
            c4=1/6._kr
         endif
         do ig=min(g1l,g1n,g1m,g1a,g1b),max(g2l,g2n,g2m,g2a,g2b)
            wl=0
            wn=0
            wm=0
            wa=0
            wb=0
            if (ig.ge.g1l.and.ig.le.g2l) wl=wgl(ig)
            if (ig.ge.g1n.and.ig.le.g2n) wn=wgn(ig)
            if (ig.ge.g1m.and.ig.le.g2m) wm=wgm(ig)
            if (lev2) then
               if (ig.ge.g1a.and.ig.le.g2a) wa=wga(ig)
               if (ig.ge.g1b.and.ig.le.g2b) wb=wgb(ig)
            endif
            if (wl.eq.zero.and.wn.eq.zero.and.wm.eq.zero.and.&
              wa.eq.zero.and.wb.eq.zero) cycle
            do n3=1,nresp
               do n1=1,nmt
                  tmp=c0*wl*dpl(n1,n3)+c2*wm*dpm(n1,n3)+c4*wn*dpn(n1,n3)
                  if (lev2) tmp=tmp+c1*wa*dqa(n1,n3)+c3*wb*dqb(n1,n3)
                  sens(n1,ig,n3)=sens(n1,ig,n3)+(ee-eel)*tmp
               enddo
            enddo
         enddo
      enddo
      deallocate(dpl,dpn,wgl,wgn,fpe,ifp,fps,dpm,wgm)
      deallocate(dqa,dqb,wga,wgb)
      do i1=1,ngn
         rat=0
         if (sflx(i1).ne.zero) rat=cflx(i1)/sflx(i1)
         do n3=1,nresp
            do n1=1,nmt
               sens(n1,i1,n3)=sens(n1,i1,n3)*rat
            enddo
         enddo
      enddo
      go to 7100
   endif
   do i1=1,ngn
      frac=0
      elo=egn(i1)
      ehi=egn(i1+1)
      e=elo
      call cssammy(e,sigpl,sigal,sigxl,mmtres,nmtres,ncoef,nresp,ier)
      if (e.gt.enode(nodes)) then
         do n1=1,nmtres+2
            sigpl(n1)=0
         enddo
         do n1=1,nmtres
            do n2=1,nresp
               sigxl(n2,n1)=0
            enddo
         enddo
      endif
      call egtwtf(e,enext,idis,lord,wtl)
      ee=elo
      eel=ee
      enext=ehi
   100 continue
      if (ee.gt.enode(nodes)) then
         enext=ehi
      else if (ee.eq.enode(nodes)) then
         enext=sigfig(enode(nodes),7,+1)
      else
         if ((1+eps)*ee.lt.enext) enext=(1+eps)*ee
         i2=1
         do while (enode(i2).le.ee.and.i2.lt.nodes)
            i2=i2+1
         enddo
         if (i2.le.nodes.and.enode(i2).lt.enext) enext=enode(i2)
         ! modified (DLA, IAEA, 2 Dec 2026): at least npgs points per
         ! group.  The step was limited only by 1 %, the weight function
         ! and the resonance nodes, with a 1 % midpoint test on the cross
         ! sections: a group narrower than ~1 % of its energy got one
         ! panel and the derivatives near a resonance were badly
         ! integrated (ENDF/B-VIII.1 Cu-63, 1 eV groups at 3.3 keV:
         ! up to 11 % for capture, 44 % for elastic against a
         ! brute-force calculation)
         if (ee+(ehi-elo)/npgs.lt.enext) enext=ee+(ehi-elo)/npgs
         if (enext.gt.ehi) enext=ehi
      endif
      ee=enext
      nbis=0  ! (DLA, IAEA, 3 Dec 2026)
   110 continue
      needg=.false.  ! (DLA, IAEA, 3 Dec 2026)
      call cssammy(ee,sigp,siga,sigx,mmtres,nmtres,ncoef,nresp,ier)
      if (ee.gt.enode(nodes)) then
         do n1=1,nmtres+2
            sigp(n1)=0
         enddo
         do n1=1,nmtres
            do n2=1,nresp
               sigx(n2,n1)=0
            enddo
         enddo
      endif
      call egtwtf(ee,enext,idis,lord,wt)
      e=(ee+eel)/2
      call cssammy(e,sigpn,sigan,sigxn,mmtres,nmtres,ncoef,nresp,ier)
      if (e.gt.enode(nodes)) then
         do n1=1,nmtres+2
            sigpn(n1)=0
         enddo
         do n1=1,nmtres
            do n2=1,nresp
               sigxn(n2,n1)=0
            enddo
         enddo
      endif
      if (eel.lt.e) then
         do n1=1,nmtres+2
            if (ee.ge.enode(nodes)) exit
            if (abs(sigpn(n1)-(sigp(n1)+sigpl(n1))/2).gt.eps*sigpn(n1)+epm) then
               ee=e
               go to 110
            endif
         enddo
         ! modified (DLA, IAEA, 3 Dec 2026): the step was controlled only by
         ! the 1 % midpoint test on the cross sections, and the lobes of the
         ! er derivatives of narrow resonances were badly integrated
         ! (ENDF/B-VIII.1 W-184 101.9 eV, gamma about 0.07 eV: group
         ! sensitivity 15.8 for capture at 300 K against 0.23 from a
         ! brute-force calculation; Cu-63 650 eV: -3.2 against -0.73).
         ! The midpoint test is now also applied to the changes
         ! sd*dsig/dp of the parameters (see samok)
         if (ee.lt.enode(nodes).and.ee-eel.gt.1.e-9_kr*ee) then
            if (.not.samok(sigxl,sigxn,sigx,sigpn)) then
               if (nbis.lt.nbismx) then
                  nbis=nbis+1
                  ee=e
                  go to 110
               else
                  nbisw=nbisw+1
               endif
            endif
         endif
      else
         write(strng1,'(''convergence issue for e='',1p,e10.3)') eel
         call mess('rpxsamm',strng1,'check reconstructed xs for steep increase')
      endif
      ! derived-coefficient range k of the panel (eel,ee):
      ! it is taken at the panel midpoint em=(eel+ee)/2, not at its upper
      ! end ee.  A panel ending exactly on a range boundary ek(i) belongs
      ! to range i-1, and the case ee=ek(nek+1) (upper end of the last
      ! range, where the old test left k=0) no longer occurs.
      ! An energy above the last range keeps the coefficients of the last
      ! range; an energy below the first range stops (DLA, IAEA, 13 Oct 2026).
      ! (DLA, IAEA, 3 Dec 2026) the panel (eel,ee) is integrated with the
      ! trapezoid and one richardson step (simpson, with the midpoint of
      ! the tests), and a second step (weights 7,32,12,32,7 /90) with the
      ! quarter points on the panels marked by samok (needg); the cross
      ! sections, the derivatives and the flux are integrated alike
      etmp=enext
      call egtwtf(e,etmp,idis,lord,wtm)
      npan=npan+1
      lev2=needg.and.ee.lt.enode(nodes).and.eel.lt.e
      if (lev2) then
         nlev2=nlev2+1
         eq=(eel+e)/2
         call cssammy(eq,sigq1,sigaq,sigxq1,mmtres,nmtres,ncoef,nresp,ier)
         etmp=enext
         call egtwtf(eq,etmp,idis,lord,wq1)
         eq=(e+ee)/2
         call cssammy(eq,sigq3,sigaq,sigxq3,mmtres,nmtres,ncoef,nresp,ier)
         etmp=enext
         call egtwtf(eq,etmp,idis,lord,wq3)
         c0=7/90._kr
         c1=32/90._kr
         c2=12/90._kr
         c3=32/90._kr
         c4=7/90._kr
      else
         c0=1/6._kr
         c1=0
         c2=4/6._kr
         c3=0
         c4=1/6._kr
      endif
      wte=c0*wtl+c2*wtm+c4*wt
      do n1=1,nmtres+2
         spe(n1)=c0*sigpl(n1)*wtl+c2*sigpn(n1)*wtm+c4*sigp(n1)*wt
      enddo
      sxe=c0*sigxl*wtl+c2*sigxn*wtm+c4*sigx*wt
      if (lev2) then
         wte=wte+c1*wq1+c3*wq3
         do n1=1,nmtres+2
            spe(n1)=spe(n1)+c1*sigq1(n1)*wq1+c3*sigq3(n1)*wq3
         enddo
         sxe=sxe+c1*sigxq1*wq1+c3*sigxq3*wq3
      endif
      em=(eel+ee)/2
      k=0
      do i=1,nek
         if (em.ge.ek(i).and.em.lt.ek(i+1)) k=i
      enddo
      if (k.eq.0) then
        if (em.ge.ek(nek+1)) then
          k=nek
        else
          write(strng1,'(''energy issue for e='',1p,e13.5)') em
          call error('rpxsam',strng1,' check ek energy grid')
        endif
      endif
      ! modified (DLA, IAEA, 30 Nov 2026): cssammy returns sigp(1) total,
      ! sigp(2) elastic, sigp(3) fission, sigp(4) capture and sigp(2+i)
      ! for the other channels mmtres(i), i>=3, except fission.  The
      ! fission index 3 was overwritten by i+2 (sigp(5), not set by
      ! cssammy) when mmtres(i)=18.  A total (mt1) evaluated directly
      ! in mf33 (akxy(n2,n1)/=0 with mts(n2)=1) is now the sammy total:
      ! sigs with sigp(1) and the sensitivity with the sum of the
      ! derivatives of all the channels (it was 0: mt1 is not in mmtres,
      ! so mt1 got no mf32 contribution).
      do n1=1,nmt
         do n2=1,nmt
            k2=0
            if (mts(n2).eq.1) k2=1
            if (mts(n2).eq.2) k2=2
            if (mts(n2).eq.18) k2=3
            if (mts(n2).eq.102) k2=4
            do i=3,nmtres
               if (mts(n2).eq.mmtres(i).and.mmtres(i).ne.18) k2=i+2
            enddo
            if (k2.ne.0) then
               sigs(i1,n1)=sigs(i1,n1)+akxy(n2,n1,k)*(ee-eel)*spe(k2)
            endif
         enddo
      enddo
      do n1=1,nmt
         do n2=1,nmt
            if (akxy(n2,n1,k).eq.zero) cycle
            if (mts(n2).eq.1) then
               do k2=1,nmtres
                  do n3=1,nresp
                     sens(n1,i1,n3)=sens(n1,i1,n3)+akxy(n2,n1,k)*&
                       (ee-eel)*sxe(n3,k2)
                  enddo
               enddo
               cycle
            endif
            k2=0
            do i=1,nmtres
               if (mts(n2).eq.mmtres(i)) k2=i
            enddo
            if (k2.ne.0) then
               do n3=1,nresp
                  sens(n1,i1,n3)=sens(n1,i1,n3)+akxy(n2,n1,k)*&
                    (ee-eel)*sxe(n3,k2)
               enddo
            endif
         enddo
      enddo
      sflx(i1)=sflx(i1)+(ee-eel)*wte
      if (sigp(1).ne.zero) frac=frac+(ee-eel)*wte
      do n1=1,nmtres+2
         sigpl(n1)=sigp(n1)
      enddo
      eel=ee
      wtl=wt
      do n1=1,nmtres
         do n3=1,ncoef
            sigal(n3,n1)=siga(n3,n1)
         enddo
         do n3=1,nresp
            sigxl(n3,n1)=sigx(n3,n1)
         enddo
      enddo
      if (ee.lt.ehi) go to 100

      !--adjust to groupr cross sections
      ! modified (DLA, IAEA, 1 Dec 2026): the relative sensitivity was
      ! dsig_res/sig_res (sigs: mf2 resonance cross section only, at
      ! 0 K), so the mf3 background in the resolved range was not in the
      ! denominator and the relative covariance was overestimated where
      ! the background matters (e.g. ENDF/B-VIII.1 Cu-63 capture).  The
      ! sensitivity is now the group average of the 0 K derivative
      ! (sens/sflx) times the groupr flux and the factor
      ! sig_g(tempin)/sig_g(tlow) of rpx32t (fcm32), so that the relative
      ! sensitivity is dsig_g/sig_g(tlow) of the tape, background included.
      ! frac is no longer needed (sens/sflx is the full-group average).
      frac=frac/sflx(i1)
      do n1=1,nmt
         rat=0
         if (sflx(i1).ne.zero) rat=cflx(i1)*fcm32(n1,i1)/sflx(i1)
         do n3=1,nresp
            sens(n1,i1,n3)=sens(n1,i1,n3)*rat
         enddo
      enddo

      !--continue the group loop
   enddo
 7100 continue
   ! (DLA, IAEA, 3 Dec 2026) messages of the derivative midpoint test
   if (nbisw.gt.0) then
      write(strng1,'(i8,'' panels reached'',i3,'' bisections'')') nbisw,&
        nbismx
      call mess('rpxsamm',strng1,'derivative midpoint test not met there')
   endif
   if (nnfin.gt.0) then
      write(strng1,'(i8,'' non-finite derivative values'')') nnfin
      call mess('rpxsamm',strng1,'not used in the midpoint test')
   endif
   ! (DLA, IAEA, 3 Dec 2026) panels integrated with the second step
   write(strng1,'(i9,'' of'',i9,'' panels with 2 richardson steps'')')&
     nlev2,npan
   call mess('rpxsamm',strng1,' ')
   deallocate(sdp,sigq1,sigq3,spe,sigaq,sigxq1,sigxq3,sxe)

   deallocate(sigp)
   deallocate(sigpl)
   deallocate(siga)
   deallocate(sigal)
   deallocate(sigx)
   deallocate(sigxl)
   deallocate(sigs)

   !--fold sensitivities with covariances to get cross reaction values
   ! modified (DLA, IAEA, 2 Dec 2026): the fold S*C*S^T was one loop
   ! nest over (ig,ig2,i,j,n1,n2), ngn**2*nresp**2*nmt**2 operations
   ! (ENDF/B-VIII.1 Cu-63, 3999 parameters: 170 s with 30 groups, hours
   ! with VITAMIN-J).  It is now done in two steps, T = S(n1)*C (only the
   ! nonzero C elements) and crr = T*S(n2)^T (only the nonzero
   ! sensitivities), ngn*nnz(C)*nmt + ngn**2*nresp*nmt**2 operations.
   ! Same sums in another order: equal to rounding.
   call timer(time)
   write(strng1,'("sensitivities done",24x,f8.1,"s")') time
   call mess('rpxsamm',strng1,'')
   allocate(crr(ngn,ngn,nmt,nmt))
   crr=0
   allocate(fs1(ngn,nresp))
   allocate(ftc(ngn,nresp))
   do n1=1,nmt
      do i=1,nresp
         do ig=1,ngn
            fs1(ig,i)=sens(n1,ig,i)
         enddo
      enddo
      ftc=0
      do j=1,nresp
         do i=1,nresp
            tmp=cov(i,j)
            if (tmp.ne.zero) then
               do ig=1,ngn
                  ftc(ig,j)=ftc(ig,j)+fs1(ig,i)*tmp
               enddo
            endif
         enddo
      enddo
      do n2=1,nmt
         do j=1,nresp
            do ig2=1,ngn
               tmp=sens(n2,ig2,j)
               if (tmp.ne.zero) then
                  do ig=1,ngn
                     crr(ig,ig2,n1,n2)=crr(ig,ig2,n1,n2)+ftc(ig,j)*tmp
                  enddo
               endif
            enddo
         enddo
      enddo
   enddo
   deallocate(fs1)
   deallocate(ftc)
   call timer(time)
   write(strng1,'("fold done",33x,f8.1,"s")') time
   call mess('rpxsamm',strng1,'')

   !--clean up allocated arrays
   deallocate(sens)
   deallocate(cov)
   deallocate(enode)
   deallocate(b)

   return
   contains

   logical function samok(sxl,sxm,sxn,spm)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 3 Dec 2026): midpoint test of the parameter
   ! derivatives on the panel (eel,ee).  For every parameter with a
   ! standard deviation sd>0 and every channel with a cross section
   ! above sigmin at the midpoint, the change d=sd*dsig/dp must be
   ! linear: |d_mid-(d_l+d_n)/2| <= max(epsd*|d_mid|, smind*sig_mid).
   ! The normalization only decides where the grid is refined; the
   ! integrated derivatives are not scaled.  needg is set when the test
   ! is met only by its relative part (lobes of the derivatives of a
   ! resonance): the panel then gets a second richardson step.  Non-finite values are
   ! counted (message after the loops) and not tested.
   !--------------------------------------------------------------------
   real(kr)::sxl(nresp,nmtres),sxm(nresp,nmtres),sxn(nresp,nmtres)
   real(kr)::spm(nmtres+2)
   integer::kc,jp
   real(kr)::sr,dm,dl
   samok=.true.
   needg=.false.
   do kc=1,nmtres
      if (mmtres(kc).eq.2) then
         sr=spm(2)
      else if (mmtres(kc).eq.102) then
         sr=spm(4)
      else if (mmtres(kc).eq.18) then
         sr=spm(3)
      else
         sr=spm(kc+2)
      endif
      if (.not.(sr.gt.sigmin)) cycle
      do jp=1,nresp
         if (sdp(jp).le.zero) cycle
         dm=sdp(jp)*sxm(jp,kc)
         dl=abs(dm-sdp(jp)*(sxl(jp,kc)+sxn(jp,kc))/2)
         if (.not.(dl.le.huge(dl))) then
            nnfin=nnfin+1
            cycle
         endif
         if (dl.gt.max(epsd*abs(dm),smind*sr)) then
            samok=.false.
            return
         endif
         ! accepted by the relative part with a change above sming*sig:
         ! second richardson step
         if (dl.gt.sming*sr) needg=.true.
      enddo
   enddo
   end function samok

   subroutine samdp(e,sx,dp)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): derivatives of the nmt reactions at
   ! e (coefficients akxy of the range of e), as in the 0 K loop
   !--------------------------------------------------------------------
   real(kr)::e,sx(nresp,nmtres),dp(nmt,nresp)
   integer::kk,ii,m1,m2,kx
   character(60)::st
   kk=0
   do ii=1,nek
      if (e.ge.ek(ii).and.e.lt.ek(ii+1)) kk=ii
   enddo
   if (kk.eq.0) then
      if (e.ge.ek(nek+1)) then
         kk=nek
      else
         write(st,'(''energy issue for e='',1p,e13.5)') e
         call error('samdp',st,' check ek energy grid')
      endif
   endif
   dp=0
   do m1=1,nmt
      do m2=1,nmt
         if (akxy(m2,m1,kk).eq.zero) cycle
         if (mts(m2).eq.1) then
            do kx=1,nmtres
               dp(m1,:)=dp(m1,:)+akxy(m2,m1,kk)*sx(:,kx)
            enddo
            cycle
         endif
         kx=0
         do ii=1,nmtres
            if (mts(m2).eq.mmtres(ii)) kx=ii
         enddo
         if (kx.ne.0) dp(m1,:)=dp(m1,:)+akxy(m2,m1,kk)*sx(:,kx)
      enddo
   enddo
   return
   end subroutine samdp

   subroutine dopwg(e,al,s1,cc,wg,ga,gb)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): broadened group weights W_g(e) of
   ! the groups ga..gb reached by the kernel at e (see rpxgrd)
   !--------------------------------------------------------------------
   real(kr)::e,al,s1,cc,wg(*)
   integer::ga,gb
   integer::gg,ns,is,iq
   real(kr)::xx,xl,xh,yl,yh,hh,yy,ss,ww,ya,yb
   real(kr),dimension(6),parameter::gx=(/-0.9324695142031521_kr,&
     -0.6612093864662645_kr,-0.2386191860831969_kr,0.2386191860831969_kr,&
     0.6612093864662645_kr,0.9324695142031521_kr/)
   real(kr),dimension(6),parameter::gw=(/0.1713244923791704_kr,&
     0.3607615730481386_kr,0.4679139345726910_kr,0.4679139345726910_kr,&
     0.3607615730481386_kr,0.1713244923791704_kr/)
   xx=sqrt(e)
   xl=max(zero,xx-cc)**2
   xh=(xx+cc)**2
   ga=1
   do while (ga.lt.ngn.and.egn(ga+1).le.xl)
      ga=ga+1
   enddo
   gb=ga
   do while (gb.lt.ngn.and.egn(gb+1).lt.xh)
      gb=gb+1
   enddo
   do gg=ga,gb
      yl=max(sqrt(egn(gg)),xx-cc)
      yh=min(sqrt(egn(gg+1)),xx+cc)
      if (ebrd.gt.zero) yh=min(yh,sqrt(ebrd))  ! (DLA, IAEA, 3 Dec 2026)
      ss=0
      if (yh.gt.yl) then
         ns=max(1,ceiling((yh-yl)/s1),ceiling(log(yh/yl)/log(1.25_kr)))
         do is=1,ns
            ya=yl+(yh-yl)*(is-1)/ns
            yb=yl+(yh-yl)*is/ns
            if (yh/yl.gt.1.25_kr) then
               ya=yl*(yh/yl)**(real(is-1,kr)/ns)
               yb=yl*(yh/yl)**(real(is,kr)/ns)
            endif
            hh=yb-ya
            do iq=1,6
               yy=ya+0.5e0_kr*hh+0.5e0_kr*hh*gx(iq)
               ww=exp(-al*(xx-yy)**2)-exp(-al*(xx+yy)**2)
               ss=ss+gw(iq)*0.5e0_kr*hh*dopwt(yy*yy)*ww/yy
            enddo
         enddo
      endif
      wg(gg)=sqrt(al/pi)*xx*ss
   enddo
   return
   end subroutine dopwg

   end subroutine rpxsamm

   subroutine rpxlc0(nwscr,a)
   !--------------------------------------------------------------------
   ! Resolved resonances: lru=1, lcomp=0
   !-------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use physics ! provides amassn
   use util ! provides error,mess
   ! externals
   integer::nwscr
   real(kr)::a(nwscr)
   ! internals
   integer::nl,iloc,nrs,i,nr,ig,j,loop,igind,inow,id,ig1,ig2,ij,ii
   integer::nb,nw,jd
   integer,parameter::maxnls=10
   integer,parameter::maxe=600000
   integer::istloc(maxnls)
   real(kr)::awri,aw,sum,den,fl,ajmax,aj
   real(kr)::er,rho,ser,per,corr,ebc,e1,ekp
   real(kr)::er1,er2,er3,er4,er5,er6,s,ds
   real(kr)::der,gtot,ec  ! (DLA, IAEA, 3 Dec 2026)
   real(kr),dimension(:,:),allocatable::sig
   real(kr),dimension(:,:,:),allocatable::gsig
   real(kr)::sig1(4)
   real(kr),dimension(:,:,:),allocatable::sens
   real(kr)::cov(5,5)
   real(kr)::ag(6),aa(3),aa2(3)
   character(60)::strng1,strng2
   logical::lneger
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::half=0.5e0_kr
   real(kr),parameter::zero=0

   allocate(sig(maxe,5))
   allocate(gsig(4,ngmax,6))
   allocate(sens(4,6,ngmax))
   sig=0.
   gsig=0.
   sens=0.

   lneger=.false.

   if (isr.ne.0) then
      write(strng1,'(''lcomp=0, scattering radius uncertainty is '',&
                    &''not included'')')
      call mess('rpxlc0',strng1,' ')
   endif

   !--resolved resonance parameters (lru=1)
   !--compatible resolved resonance subsection format (lcomp=0)
   if (nls.gt.maxnls) then
      write(strng2,'(''nls='',i8,''  maxnls='',i8)') nls,maxnls
      call error('rpxlc0','storage exceeded.',strng2)
   endif
   do nl=1,nls
      istloc(nl)=lptr
      call listio(nendf,0,0,a(lptr),nb,nw)
      lptr=lptr+nw
      if (nb.gt.0) then
         if ((lptr+nb-1).gt.nwscr) then
            write(strng2,'(''need '',i7,'' words but only '',&
              &i7,'' allocated'')') lptr+nb-1,nwscr
            call error('rpxlc0','scr storage exceeded',strng2)
         endif
         do while (nb.ne.0)
            call moreio(nendf,0,0,a(lptr),nb,nw)
            lptr=lptr+nw
         enddo
      endif
   enddo

   !--loop over l states
   do 160 nl=1,nls
      iloc=istloc(nl)
      awri=a(iloc)
      ll=nint(a(iloc+2))
      nrs=nint(a(iloc+5))
      arat=awri/(awri+1)
      aw=amassn*awri
      ra=rc1*aw**third+rc2
      ral=ra
      apl=ap
      if (naps.eq.1) then
         ral=apl
         ra=ap
      endif
      if (lrf.eq.2) then
         sum=0
         den=4*spi+2
         fl=ll
         ajmin=abs(abs(spi-fl)-half)
         ajmax=spi+fl+half
         nj=nint(ajmax-ajmin+1)
         aj=ajmin
         do i=1,min(10,nj)
            gj(i)=(2*aj+1)/den
            aj=aj+1
            sum=sum+gj(i)
         enddo
         diff=2*fl+1-sum
      endif
      inow=iloc+6

      !--loop over all resonances
      do 170 nr=1,nrs
         er=abs(a(inow))
         rho=cwaven*arat*sqrt(er)*ral
         call efacts(ll,rho,ser,per)
         aa(1)=ser
         aa(2)=per
         aa(3)=0

         do ig=1,ngn
            do j=1,6
               do i=1,4
                  gsig(i,ig,j)=0
                  sens(i,j,ig)=0
              enddo
            enddo
         enddo

         do 180 loop=1,6
            do j=1,6
               ag(j)=a(inow+j-1)
            enddo
            do j=1,3
               aa2(j)=aa(j)
            enddo
            ! modified (DLA, IAEA, 3 Dec 2026), as in rpxlc12: the er step
            ! was 1e-4*|er|; now min(1e-4*|er|,0.01*gamma), not below
            ! 1e-9*|er| (gamma = total width), and the grid is refined to
            ! gamma/50 within 20 gamma of the resonance (see below)
            gtot=abs(ag(3))
            if (gtot.eq.zero) gtot=abs(ag(4))+abs(ag(5))+abs(ag(6))
            der=1.e-4_kr*er
            if (gtot.gt.zero) der=min(der,0.01e0_kr*gtot)
            der=max(der,1.e-9_kr*er)
            if (loop.eq.2) then
               if (ag(1).lt.zero) then
                  ag(1)=ag(1)-der
                  lneger=.false.
               else
                  do ig1=1,ngn
                     if (ag(1).ge.egn(ig1).and.ag(1).lt.egn(ig1+1)) exit
                  enddo
                  e1=ag(1)+der
                  do ig2=ig1,ngn
                     if (e1.ge.egn(ig2).and.e1.lt.egn(ig2+1)) exit
                  enddo
                  if (ig1.eq.ig2) then
                     ag(1)=e1
                     lneger=.false.
                  else
                     ag(1)=ag(1)-der
                     lneger=.true.
                  endif
               endif
               rho=cwaven*arat*sqrt(abs(ag(1)))*ral
               call efacts(ll,rho,ser,per)
               aa2(1)=ser
               aa2(2)=per
            else if (loop.eq.3) then
               go to 180
            else if (loop.ge.4.and.loop.le.6) then
               if (ag(loop).eq.0.) go to 180
               ag(loop)=ag(loop)*1.01e0_kr
               ag(3)=ag(4)+ag(5)+ag(6)
            endif
            e1=elg
            ii=0
            if (nr.eq.1) then
               er1=er/10
               er2=er*10
            else if (er.le.1.e+2_kr) then
               er1=er/4
               er2=er*4
            else
               er1=er/2.5e0_kr
               er2=er*2.5e0_kr
            endif
            if (loop.eq.2) then
               er3=abs(ag(1))*0.995e0_kr
               er4=abs(ag(1))*1.005e0_kr
               er5=abs(ag(1))*0.9992e0_kr
               er6=abs(ag(1))*1.0008e0_kr
            else
               er3=er*0.995e0_kr
               er4=er*1.005e0_kr
               er5=er*0.9992e0_kr
               er6=er*1.0008e0_kr
            endif
            go to 220

  210       continue
            if (e1.ge.er5.and.e1.le.er6) then
               ekp=1.000001e0_kr
            else if (e1.ge.er3.and.e1.le.er4) then
               ekp=1.00001e0_kr
            else if (e1.ge.er1.and.e1.le.er2) then
               ekp=1.0018e0_kr
            else
               ekp=1.02e0_kr
            endif
            ! (DLA, IAEA, 3 Dec 2026) step at most gamma/50 within 20 gamma
            ! of the resonance of this loop (not below 2e-7*e)
            ec=abs(ag(1))
            if (gtot.gt.zero.and.abs(e1-ec).lt.20*gtot) then
               ekp=min(ekp,1+gtot/(50*e1))
               ekp=max(ekp,1+2.e-7_kr)
            endif
            e1=e1*ekp
            ebc=e1/ekp
            if (ebc.lt.elr.and.e1.gt.elr) e1=elr
            if (ebc.lt.ehr.and.e1.gt.ehr) e1=ehr

  220       continue
            if (e1.gt.ehg) e1=ehg
            if (e1.ge.elr.and.e1.le.ehr) then
               if (lrf.eq.1) then
                  call ssslbw(e1,sig1,ag,aa2)
               else if (lrf.eq.2) then
                  call ssmlbw(e1,sig1,ag,aa2)
               else
                  write(strng2,'(''lrf='',i4,'' for lcomp=0'')')lrf
                 call error('rpxlc0','not allowed lrf.',strng2)
               endif
            else
               do i=1,4
                  sig1(i)=0
               enddo
            endif
            ii=ii+1
            if (ii.gt.maxe) call error('rpxlc0',&
              'number of pointwise xsec of resonance exceeded.',&
     &         'please increase the maxe parameter.')
            do i=1,4
               sig(ii,i)=sig1(i)
            enddo
            sig(ii,5)=e1
            if (e1.ge.ehg) go to 230
            go to 210

  230       continue
            call rpxgrx(ngn,egn,sig,ii,gsig(1,1,loop),a,nwscr)
  180    continue

         do ig=1,ngn
            if (gsig(1,ig,1).gt.zero) then
               do j=1,4
                  do i=1,5
                     if (gsig(j,ig,i+1).le.zero) cycle
                     s=gsig(j,ig,i+1)-gsig(j,ig,1)
                     if (i.eq.1) then
                        ! Parameter is resonance energy
                        if (lneger) s=-s
                        s=s/der  ! (DLA, IAEA, 3 Dec 2026) was 10000*s/er
                        ij=1
                     else if (i.eq.2) then
                        ! Parameter is total width (irrelevant)
                        ij=5
                     else
                        ! Parameter is width
                        if (a(inow+i).eq.zero) cycle
                        s=100*s/a(inow+i)
                        ij=i-1
                     endif
                     if (abs(s).ge.1.e-10_kr) sens(j,ij,ig)=s*cflx(ig)*abn
                  enddo
               enddo
               ! sig(tempin)/sig(tlow) factor of the partials, and the
               ! same change added to the total (DLA, IAEA, 1 Dec 2026),
               ! see rpx32t
               do ij=1,5
                  ds=0
                  do j=2,4
                     ds=ds+(fct32(j,ig)-1)*sens(j,ij,ig)
                     sens(j,ij,ig)=sens(j,ij,ig)*fct32(j,ig)
                  enddo
                  sens(1,ij,ig)=sens(1,ij,ig)+ds
               enddo
            endif
         enddo
         do j=1,5
            do i=1,5
               cov(i,j)=0
            enddo
         enddo

         inow=inow+6
         cov(1,1)=a(inow)
         do i=2,5
            do j=2,i
               inow=inow+1
               cov(i,j)=a(inow)
               cov(j,i)=a(inow)
            enddo
         enddo

         !--check for bad covariance data
         inow=inow+2
         if (iverf.eq.6) then
            ! For ENDFB/6 only four parameters per resonance
            jd=5
            do i=1,5
               id=i
               if (cov(i,5).ne.zero) then
                  write(strng2,'('' resonance parameters '',i1,'' and '',i1,&
                    &'' at er='',1pe12.4)') id,jd,er
                  call error('rpxlc0','bad covariance data for',strng2)
               endif
            enddo
         endif
         do i=1,5
            id=i
            jd=i
            if (cov(i,i).lt.zero) then
               write(strng2,'('' resonance parameters '',i1,'' and '',i1,&
                 &'' at er='',1pe12.4)') id,jd,er
               call error('rpxlc0','bad covariance data for',strng2)
            endif
         enddo
         do i=1,5
            id=i
            do j=1,5
               jd=j
               if (cov(i,i).gt.zero.and.cov(j,j).gt.zero) then
                  corr=cov(i,j)/sqrt(cov(i,i)*cov(j,j))
                  if (abs(corr).ge.1.0001e0_kr) then
                     if (abs(corr).gt.2.e0_kr) then
                        write(strng2,'('' resonance parameters '',i1,&
                          &'' and '',i1,'' at er='',1pe12.4)') id,jd,er
                     endif
                     call error('rpxlc0','bad covariance data for',strng2)
                     write(strng1,'(''correlation coeff.='',f8.4)') corr
                     write(strng2,'(''for resonance parameters '',i1,&
                       &'' and '',i1,'' at er='',1pe12.4)') i,j,er
                     call mess('rpxlc0',strng1,strng2)
                  endif
               else
                  if (cov(i,j).ne.zero) then
                     write(strng2,'('' resonance parameters '',i1,&
                       &'' and '',i1,'' at er='',1pe12.4)') id,jd,er
                     call error('rpxlc0','bad covariance data for',strng2)
                  endif
               endif
            enddo
         enddo

         igind=0
         do ig=1,ngn
            if (gsig(1,ig,1).le.zero) then
               igind=igind+(ngn-ig+1)
               cycle
            endif
            do ig2=ig,ngn
               igind=igind+1
               do i=1,5
                  if (sens(1,i,ig).eq.zero.and.sens(2,i,ig).eq.zero&
                    .and.sens(3,i,ig).eq.zero.and.sens(4,i,ig).eq.zero) cycle
                  do j=1,5
                     if (abs(cov(i,j)).le.zero) cycle
                     cff(igind)=cff(igind)+cov(i,j)*sens(3,i,ig)*sens(3,j,ig2)
                     cgg(igind)=cgg(igind)+cov(i,j)*sens(4,i,ig)*sens(4,j,ig2)
                     cee(igind)=cee(igind)+cov(i,j)*sens(2,i,ig)*sens(2,j,ig2)
                     ctt(igind)=ctt(igind)+cov(i,j)*sens(1,i,ig)*sens(1,j,ig2)
                  enddo
               enddo
            enddo
            if (ig.gt.nresg) nresg=ig
         enddo

         igind=0
         do ig=1,ngn
            do ig2=1,ngn
               igind=igind+1
               do i=1,5
                  if (sens(1,i,ig).eq.zero.and.sens(2,i,ig).eq.zero&
                   .and.sens(3,i,ig).eq.zero.and.sens(4,i,ig).eq.zero) cycle
                  do j=1,5
                     if (abs(cov(i,j)).le.zero) cycle
                     cef(igind)=cef(igind)+cov(i,j)*sens(2,i,ig)*sens(3,j,ig2)
                     ceg(igind)=ceg(igind)+cov(i,j)*sens(2,i,ig)*sens(4,j,ig2)
                     cfg(igind)=cfg(igind)+cov(i,j)*sens(3,i,ig)*sens(4,j,ig2)
                  enddo
               enddo
            enddo
         enddo

  170    continue
  160 continue

   !--end of do loops
   ifresr=1

   deallocate(sig)
   deallocate(gsig)
   deallocate(sens)

   return
   end subroutine rpxlc0

   subroutine rpxlc12(nwscr,a,iest,ieed)
   !--------------------------------------------------------------------
   ! Resolved resonances: lru=1, lcomp=1 or 2
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   use physics ! provides amassn
   use util ! provides error,mess
   ! externals
   integer::nwscr,iest,ieed
   real(kr)::a(nwscr)
   ! internals
   integer::nb,nw,lru1,lrf1,lb,i,ig,ig2,il,ii2,ii1,ipp,j
   integer::loopm,loopn,loop,ns,nrs1,nsmax,ipos,l1,l2,l3
   integer::lb2,lldum,igind,ipara,itmp,ilnum,ind,ii
   integer::imess,inow,jj,lll,nrs
   integer,parameter::maxe=600000
   integer,parameter::mxnpar=7000
   integer,parameter::maxb=30000
   real(kr)::awri,aw,eres,ajres,backdt,backdt2,backdt3,ajres2
   real(kr)::eres2,gwidth,rho,rr,rr2,ser,per,tmp
   real(kr)::dap2,der
   real(kr)::aplorg(10)
   real(kr),dimension(:),allocatable::b
   real(kr),dimension(:,:),allocatable::sigr
   real(kr),dimension(:,:),allocatable::sigp
   real(kr),dimension(:,:),allocatable::gsig
   real(kr),dimension(:,:,:),allocatable::sens
   real(kr),dimension(:,:),allocatable::cov
   real(kr),dimension(:),allocatable::pneorg
   real(kr),dimension(:,:),allocatable::fu,fk  ! (DLA, IAEA, 2 Dec 2026)
   real(kr),dimension(:,:,:),allocatable::fm
   integer::nng,kl,kp,jg
   integer::ifres  ! (DLA, IAEA, 2 Dec 2026)
   integer,dimension(7),parameter::kpk=(/3,4,2,1,2,2,3/)
   integer,dimension(7),parameter::kpl=(/3,4,2,1,3,4,4/)
   real(kr)::time
   integer::llmat(5)
   character(60)::strng1,strng2
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::zero=0

   allocate(b(maxb))
   allocate(sigr(maxe,5))
   allocate(sigp(maxe,5))
   allocate(gsig(4,ngmax))
   allocate(sens(4,mxnpar,ngmax))
   allocate(cov(mxnpar,mxnpar))
   allocate(pneorg(10000))
   b=0.
   sigr=0.
   sigp=0.
   gsig=0.
   sens=0.
   cov=0.
   pneorg=0.

   !--general resolved resonance subsection formats (lcomp=1)
   !--compact resolved resonance subsection formats (lcomp=2)
   imess=0
   if (lcomp.eq.1) then
      call contio(nendf,0,0,a(lptr),nb,nw)
      awri=c1h
      nsrs=n1h
      nlrs=n2h
      if (nsrs.gt.0) then
         arat=awri/(awri+1)
         aw=amassn*awri
         ra=rc1*aw**third+rc2
         ral=ra
         apl=ap
      endif
      if (nsrs.le.0) go to 600
   else
      call rpxlc2(nwscr,cov,mxnpar,a)
   endif

   !--write MF=2 data on b array
   call rskiprp(nscr6,b,isrr,ier,maxb)
   call contio(nscr6,0,0,b,nb,nw)
   lru1=l1h
   lrf1=l2h
   if (lrf1.eq.7) call error('rpxlc12','cannot handle RML with isammy=0',' ')
   lb=7
   call contio(nscr6,0,0,b(lb),nb,nw)
   nls1=n1h
   if (lru.ne.lru1.or.lrf.ne.lrf1) then
      write(strng2,'(''lru/lrf(mf=32)='',i3,''/'',i3,&
        &''  vs.  lru/lrf(mf=2)='',i3,''/'',i3)')lru,lrf,lru1,lrf1
      call error('rpxlc12','different type of resonance for lcomp=1',strng2)
   endif
   lb=lb+6
   l2=lb

   do il=1,nls1
      itmp=l2
      call listio(nscr6,0,0,b(l2),nb,nw)
      l2=l2+nw
      if (nb.gt.0) then
         if ((l2+nb-1).gt.maxb) then
            write(strng2,'(''need '',i7,'' words but only '',&
              &i7,'' allocated'')') l2+nb-1,maxb
            call error('rpxlc12','b array storage exceeded',strng2)
         endif
         do while (nb.ne.0)
            call moreio(nscr6,0,0,b(l2),nb,nw)
            l2=l2+nw
         enddo
      endif

      ind=itmp
      if (lrf1.eq.3) then
         apl=b(ind+1)
         if (apl.eq.zero) apl=ap
      endif
      if (naps.eq.1) then
         ral=apl
         ra=ap
      endif
      ll=nint(b(ind+2))
      llmat(il)=ll
      nrs1=nint(b(ind+5))
      do nr=1,nrs1
         rho=cwaven*arat*sqrt(abs(b(ind+6*nr)))*ral
         call efacts(ll,rho,ser,per)
         b(l2)=ser
         b(l2+1)=per
         b(l2+2)=0
         l2=l2+3
      enddo
   enddo

   lb2=l2
   l3=lb2

   !--end of writing MF=2 data to b array

   if (lcomp.eq.1) then
      lptr=lptr+6
      nsmax=nsrs
   else
      nsmax=1
   endif

   !--loop over the number of "sections" of covariance matrix
   !--store that information in array "a"
   do ns=1,nsmax
      if (lcomp.eq.1) then
         l1=lptr
         call listio(nendf,0,0,a(l1),nb,nw)
         l1=l1+nw
         if (nb.gt.0) then
            if ((l1+nb-1).gt.nwscr) then
               write(strng2,'(''need '',i7,'' words but only '',&
                 &i7,'' allocated'')') l1+nb-1,nwscr
               call error('rpxlc12','a array storage exceeded',strng2)
            endif
            do while (nb.ne.0)
               call moreio(nendf,0,0,a(l1),nb,nw)
               l1=l1+nw
            enddo
         endif
         mpar=nint(a(lptr+2))
         nrb=nint(a(lptr+5))
         nvs1=6*nrb
         npar=mpar*nrb
         if (npar+1.gt.mxnpar) then
            write(strng2,'(''npar='',i8, '' +1 >  mxnpar='',i8)')&
              npar,mxnpar
            call error('rpxlc12','storage exceeded.', strng2)
         endif
      endif

      if (mpar.gt.4.and.lrf.le.2) then
         call error('rpxlc12','mpar.gt.4.and.lrf.le.2 not coded',' ')
      endif
      if (lrf.le.0.or.lrf.gt.3) then
         write(strng2,'(''lrf='',i3,'' is not coded.'')') lrf
         call error('rpxlc12','lcomp=1 general form.',strng2)
      endif

      !--check for presence or absence of scattering radius uncertainty
      !  data.  Advise user via mess and proceed.
      if (isr.eq.0.and.imess.eq.0) then
         imess=1
         write(strng1,'(''no scattering radius uncertainty'')')
         call mess('rpxlc12',strng1,' ')
      else if (isr.eq.1.and.imess.eq.0) then
         imess=1
         write(strng1,'(''include scattering radius uncertainty'')')
         call mess('rpxlc12',strng1,' ')
      endif

      if (isr.eq.1) then

         !--start with reference (no perturbation) calculation
         call rpendf(ii,99,0._kr,a,nwscr,sigr,-1._kr,b,maxb)

         !--now perturb the system, including
         !  - perturbation of scattering radius from mf=2
         !  - perturbation of penetration factor
         inow=1
         ap=b(inow+7)
         ap=ap+dap
         b(inow+7)=ap
         nls=nint(b(inow+10))
         inow=inow+12
         itmp=1
         ! modified (DLA, IAEA, 3 Dec 2026): the original apl of each
         ! l-group is saved and restored exactly below (the restore was
         ! apl/(1+dap3), which left the apl changed for all the resonance
         ! sensitivities computed afterwards, and a zero apl changed to
         ! about ap); for lrf=1,2 the field b(inow+1) is qx, not apl, and
         ! it is no longer changed: only ap is perturbed
         if (nls.gt.size(aplorg)) call error('rpxlc12',&
           'nls exceeds the aplorg dimension',' ')
         do lll=1,nls
            aplorg(lll)=b(inow+1)
            if (lrf.eq.3) then
               apl=b(inow+1)
               if (apl.eq.0) then
                  apl=ap
               else
                  apl=apl+dap3(lll)
               endif
               b(inow+1)=apl
            else
               apl=ap
            endif
            ll=nint(b(inow+2))
            nrs=nint(b(inow+5))
            inow=inow+6
            do jj=1,nrs
               rho=cwaven*arat*sqrt(abs(b(inow+6*(jj-1))))*apl
               call efacts(ll,rho,ser,per)
               pneorg(itmp)=b(inow+6*nrs+3*(jj-1))
               pneorg(itmp+1)=b(inow+6*nrs+3*(jj-1)+1)
               itmp=itmp+2
               b(inow+6*nrs+3*(jj-1))=ser
               b(inow+6*nrs+3*(jj-1)+1)=per
            enddo
            inow=inow+6*nrs+3*nrs
         enddo
         call rpendf(ii,99,0._kr,a,nwscr,sigp,-1._kr,b,maxb)

         !--sensitivity calculation
         ! modified (DLA, IAEA, 3 Dec 2026): the change of the cross
         ! sections is kept (not divided by dap) and the covariance is
         ! built with a factor 1 below: the same result for dap/=0, and no
         ! division by zero for dap=0 with dapi/=0 (allowed by ENDF-6 with
         ! mls=nls+1; no real files known, the ENDF-6 manual and the
         ! endf-parserpy recipes were followed)
         do ii1=1,4
            do ii2=1,ii
               tmp=sigp(ii2,ii1)-sigr(ii2,ii1)
               sigp(ii2,ii1)=tmp
            enddo
         enddo
         call rpxgrx(ngn,egn,sigp,ii,gsig(1,1),a,nwscr)
         ! sig(tempin)/sig(tlow) factor of the partials, and the same
         ! change added to the total (DLA, IAEA, 1 Dec 2026), see rpx32t
         do ii1=1,ngn
            tmp=cflx(ii1)*abn
            gsig(1,ii1)=gsig(1,ii1)*tmp
            do j=2,4
               gsig(j,ii1)=gsig(j,ii1)*tmp
               gsig(1,ii1)=gsig(1,ii1)+(fct32(j,ii1)-1)*gsig(j,ii1)
               gsig(j,ii1)=gsig(j,ii1)*fct32(j,ii1)
            enddo
         enddo

         !--to get absolute standard deviation for scattering radius
         ! (DLA, IAEA, 3 Dec 2026) factor 1: gsig is already the change
         dap2=1

         !--error propagation
         igind=0
         do ig=1,ngn
            do ig2=ig,ngn
               igind=igind+1
               cff(igind)=cff(igind)+dap2*gsig(3,ig)*gsig(3,ig2)
               cgg(igind)=cgg(igind)+dap2*gsig(4,ig)*gsig(4,ig2)
               cee(igind)=cee(igind)+dap2*gsig(2,ig)*gsig(2,ig2)
               ctt(igind)=ctt(igind)+dap2*gsig(1,ig)*gsig(1,ig2)
            enddo
         enddo

         igind=0
         do ig=1,ngn
            do ig2=1,ngn
               igind=igind+1
               cef(igind)=cef(igind)+dap2*gsig(2,ig)*gsig(3,ig2)
               ceg(igind)=ceg(igind)+dap2*gsig(2,ig)*gsig(4,ig2)
               cfg(igind)=cfg(igind)+dap2*gsig(3,ig)*gsig(4,ig2)
            enddo
         enddo

         !--restore reference data
         inow=1
         ap=b(inow+7)
         ap=ap-dap
         b(inow+7)=ap
         nls=nint(b(inow+10))
         itmp=1
         inow=inow+12
         do lll=1,nls
            b(inow+1)=aplorg(lll)  ! (DLA, IAEA, 3 Dec 2026)
            nrs=nint(b(inow+5))
            inow=inow+6
            do jj=1,nrs
               b(inow+6*nrs+3*(jj-1))=pneorg(itmp)
               b(inow+6*nrs+3*(jj-1)+1)=pneorg(itmp+1)
               itmp=itmp+2
            enddo
            inow=inow+6*nrs+3*nrs
         enddo
      !--end of scattering radius uncertainty treatment
      endif

      ipos=0
      loop=0
      ifres=0
      do loopm=1,nrb
         do loopn=1,mpar
            loop=loop+1
            if (loopn.eq.1) then
               write (*,'(''Resonance number'',i5,''(/'',i5,&
                 &'')   Resonance energy'',1p,e15.7)') loopm,nrb,a(lptr+6*loopm)
            else
               write (*,'(''Resonance number'',i5,''(/'',i5,&
                 &'')   Width number'', i2)') loopm,nrb,loopn-1
            endif

            !--search aimed mf32 resonance in mf=2
            if (loopn.eq.1) then
               eres =a(lptr+6*loopm)
               ajres=a(lptr+6*loopm+1)
               il2=lb
               do il=1,nls1
                  itmp=il2
                  ipara=nint(b(il2+5))
                  if (ipara.ne.0) then
                     do ipp=1,ipara
                        il2=il2+6
                        eres2 =b(il2)
                        ajres2=b(il2+1)
                        if (eres*eres2.gt.zero) then
                           rr=abs(eres/eres2-1)
                           rr2=abs(ajres-ajres2)
                           if (rr.lt.1e-6_kr.and.rr2.lt.1e-4_kr) then
                              ipos=itmp+6+ipara*6+(ipp-1)*3
                              goto 461
                           endif
                        endif
                     enddo
                     il2=il2+6
                     il2=il2+ipara*3
                  endif
               enddo
               write(strng1,'(''E:'',1p,e12.4,'' ajres:'',e12.4)')
               call error('rpxlc12','problem',strng1)
 461           continue
               ajres=abs(ajres)
               ilnum=il
               ! (DLA, IAEA, 3 Dec 2026) total width of this resonance
               if (lrf.eq.3) then
                  rgam=abs(b(il2+2))+abs(b(il2+3))+abs(b(il2+4))+&
                    abs(b(il2+5))
               else
                  rgam=abs(b(il2+2))
                  if (rgam.eq.zero) rgam=abs(b(il2+3))+abs(b(il2+4))+&
                    abs(b(il2+5))
               endif
            endif

            !--perturbed(-)
            if (loopn.eq.1) then
               il3=il2
               backdt=b(il2)
               ! modified (DLA, IAEA, 3 Dec 2026): the er step was
               ! +-1e-4*er, larger than the total width of narrow resonances
               ! at high energy (ENDF/B-VIII.1 Mn-55 56.6 keV: 5.7 eV for
               ! gamma=3.9 eV; Ni-58 176 keV: 17.6 eV for gamma=1.9 eV), and
               ! the central difference was then not linear (errors of 10-20 %
               ! in the groups next to the resonance against a brute-force
               ! calculation).  Now min(1e-4*|er|,0.01*gamma), not below
               ! 1e-9*|er|; the grid of rpendf is refined around the
               ! resonance (see rgam)
               der=1.e-4_kr*abs(backdt)
               if (rgam.gt.zero) der=min(der,0.01e0_kr*rgam)
               der=max(der,1.e-9_kr*abs(backdt))
               b(il2)=backdt-der
               gwidth=der
               backdt2=b(ipos)
               backdt3=b(ipos+1)
               rho=cwaven*arat*sqrt(abs(b(il2)))*ral
               lldum=llmat(il)
               call efacts(lldum,rho,ser,per)
               b(ipos)=ser
               b(ipos+1)=per
            else
               if (lrf.eq.1.or.lrf.eq.2) then
                  il3=il2+loopn+1
               else if (lrf.eq.3) then
                  il3=il2+loopn
               endif
               backdt=b(il3)
               gwidth=backdt*0.01e0_kr
               b(il3)=backdt*0.99e0_kr
            endif
            ! (DLA, IAEA, 2 Dec 2026) sums without this resonance stored
            ! in the first rpendf call for it and reused (see rmc_use)
            rmc_use=.true.
            rmc_res=il2
            rmc_fill=ifres.ne.il2
            if (rmc_fill) rmc_in=0
            if (gwidth.ne.zero) then
               call rpendf(ii,ilnum,ajres,a,nwscr,sigr,eres,b,maxb)
               ifres=il2
               rmc_fill=.false.
            endif

            b(il3)=backdt
            if (loopn.eq.1) then
               b(ipos)=backdt2
               b(ipos+1)=backdt3
            endif

            !--perturbed(+)
            if (loopn.eq.1) then
               il3=il2
               b(il2)=backdt+der
               rho=cwaven*arat*sqrt(abs(b(il2)))*ral
               lldum=llmat(il)
               call efacts(lldum,rho,ser,per)
               b(ipos)=ser
               b(ipos+1)=per
            else
               b(il3)=backdt*1.01e0_kr
            endif
            if (gwidth.ne.zero) then
               call rpendf(ii,ilnum,ajres,a,nwscr,sigp,eres,b,maxb)
               ifres=il2
               rmc_fill=.false.
            endif
            rmc_use=.false.

            b(il3)=backdt
            if (loopn.eq.1) then
               b(ipos)=backdt2
               b(ipos+1)=backdt3
            endif
            if (gwidth.ne.zero) then

               !--differencing
               do ii1=1,4
                  do ii2=1,ii
                    tmp=(sigp(ii2,ii1)-sigr(ii2,ii1))/(gwidth*2)
                    sigp(ii2,ii1)=tmp
                  enddo
               enddo

               !--integration
               call rpxgrx(ngn,egn,sigp,ii,gsig(1,1),a,nwscr)
               ! sig(tempin)/sig(tlow) factor of the partials, and the
               ! same change added to the total (DLA, IAEA, 1 Dec 2026),
               ! see rpx32t
               do ig=iest,ieed
                  tmp=cflx(ig)*abn
                  sens(1,loop,ig)=gsig(1,ig)*tmp
                  do j=2,4
                    sens(j,loop,ig)=gsig(j,ig)*tmp
                    sens(1,loop,ig)=sens(1,loop,ig)+&
                      (fct32(j,ig)-1)*sens(j,loop,ig)
                    sens(j,loop,ig)=sens(j,loop,ig)*fct32(j,ig)
                  enddo
               enddo
            else
               do ig=iest,ieed
                  do j=1,4
                    sens(j,loop,ig)=0
                  enddo
               enddo
            endif

         enddo !--end of do-loop over number of parameters per resonance
      enddo !--end of do-loop over number of resonances

      if (lcomp.eq.1) then
         l3=lptr+5+nvs1
         do i=1,npar
            do j=i,npar
               l3=l3+1
               tmp=a(l3)
               cov(i,j)=tmp
               cov(j,i)=tmp
            enddo
         enddo
      endif
      rgam=0  ! (DLA, IAEA, 3 Dec 2026)
      call timer(time)
      write(strng1,'("resonance parameter loop done",13x,f8.1,"s")')time
      call mess('rpxlc12',strng1,'')

      ! modified (DLA, IAEA, 2 Dec 2026): the folds S_k^T*C*S_l were
      ! loop nests over (ig,ig2,i,j), (ieed-iest+1)**2*npar**2
      ! operations for each pair of reactions (ENDF/B-VIII.1 Pu-240,
      ! VITAMIN-J: 36 s).  They are now done in two steps for the groups
      ! iest..ieed: U = C*S_l (only the nonzero C elements), then
      ! S_k^T*U; same sums in another order (C symmetric), equal to
      ! rounding.  The results are added as before to the packed arrays
      ! (ig=1..ieed with ig2=ig..ngn, and ig2=1..ngn for the cross terms).
      nng=ieed-iest+1
      allocate(fu(npar,nng))
      allocate(fk(npar,nng))
      allocate(fm(nng,nng,7))
      fm=0
      do kl=1,4
         fu=0
         do jg=1,nng
            do j=1,npar
               tmp=sens(kl,j,iest+jg-1)
               if (tmp.ne.zero) then
                  do i=1,npar
                     if (cov(i,j).ne.zero) fu(i,jg)=fu(i,jg)+cov(i,j)*tmp
                  enddo
               endif
            enddo
         enddo
         ! pairs (k,l): 1 ff (3,3), 2 gg (4,4), 3 ee (2,2), 4 tt (1,1),
         ! 5 ef (2,3), 6 eg (2,4), 7 fg (3,4)
         do kp=1,7
            if (kpl(kp).ne.kl) cycle
            do ig=1,nng
               do i=1,npar
                  fk(i,ig)=sens(kpk(kp),i,iest+ig-1)
               enddo
            enddo
            do jg=1,nng
               do ig=1,nng
                  tmp=0
                  do i=1,npar
                     tmp=tmp+fk(i,ig)*fu(i,jg)
                  enddo
                  fm(ig,jg,kp)=tmp
               enddo
            enddo
         enddo
      enddo
      deallocate(fu)
      deallocate(fk)
      igind=0
      do ig=1,ieed
         do ig2=ig,ngn
            igind=igind+1
            if (ig.ge.iest.and.ig.le.ieed.and.ig2.ge.iest.and.ig2.le.ieed) then
               ii1=ig-iest+1
               ii2=ig2-iest+1
               cff(igind)=cff(igind)+fm(ii1,ii2,1)
               cgg(igind)=cgg(igind)+fm(ii1,ii2,2)
               cee(igind)=cee(igind)+fm(ii1,ii2,3)
               ctt(igind)=ctt(igind)+fm(ii1,ii2,4)
            endif
         enddo
         if (ig.gt.nresg) nresg=ig
      enddo
      call timer(time)
      write(strng1,'("sensitivity calculation continues",9x,f8.1,"s")')time
      call mess('rpxlc12',strng1,'')

      igind=0
      do ig=1,ieed
         do ig2=1,ngn
            igind=igind+1
            if (ig.ge.iest.and.ig.le.ieed.and.ig2.ge.iest.and.ig2.le.ieed) then
               ii1=ig-iest+1
               ii2=ig2-iest+1
               cef(igind)=cef(igind)+fm(ii1,ii2,5)
               ceg(igind)=ceg(igind)+fm(ii1,ii2,6)
               cfg(igind)=cfg(igind)+fm(ii1,ii2,7)
            endif
         enddo
      enddo
      deallocate(fm)
      call timer(time)
      write(strng1,'("sensitivity calculation completed",9x,f8.1,"s")')time
      call mess('rpxlc12',strng1,'')

   enddo
   !--end of "sections of covariance matrix" from ENDF File32

  600 continue
   if (nlrs.gt.0) then
      do ns=1,nlrs
         call listio(nendf,0,0,a(lptr),nb,nw)
         lb=nint(a(lptr+3))
         l1=lptr+nw
         if (nb.gt.0) then
            if ((l1+nb-1).gt.nwscr) then
               write(strng2,'(''need '',i7,'' words but only '',&
                 &i7,'' allocated'')') l1+nb-1,nwscr
               call error('rpxlc12','a array for nlrs storage exceeded',strng2)
            endif
            do while (nb.ne.0)
               call moreio(nendf,0,0,a(l1),nb,nw)
               l1=l1+nw
            enddo
         endif
         call error('rpxlc12','nlrs>0 not coded.',' ')
      enddo
   endif
   ifresr=1

   deallocate(b)
   deallocate(sigr)
   deallocate(sigp)
   deallocate(gsig)
   deallocate(sens)
   deallocate(cov)
   deallocate(pneorg)

   return
   end subroutine rpxlc12

   subroutine rpxlc2(nwscr,cov,mxnpar,a)
   !--------------------------------------------------------------------
   ! Resolved resonances: lru=1, lcomp=2
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use physics ! provides ammasn
   use util ! provides error
   ! externals
   integer::nwscr,mxnpar
   real(kr)::cov(mxnpar,mxnpar),a(nwscr)
   ! internals
   integer::nb,nw,i1,i2,nind,lbg,l1,l2,l3,n1,n2,n3
   integer::nn1,nn2,nnn,nx,nn2p,nm,m,ii,mm,mmm,ndigit,mbase
   integer,dimension(6)::mpid=(/0,0,0,0,0,0/)
   integer,dimension(6),parameter::mpidbw=(/1,4,5,6,0,0/)
   integer,dimension(6),parameter::mpidrm=(/1,3,4,5,6,0/)
   real(kr)::aw,awri,fd,std1,std2
   character(60)::strng2
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::half=0.5e0_kr

   if (lrf.eq.1.or.lrf.eq.2) then
      mpid=mpidbw
   elseif (lrf.eq.3) then
      mpid=mpidrm
   else
      write(strng2,'(''not ready for lrf='',i1,'', lcomp=2'')')lrf
      call error('rpxlc2',strng2,'')
   endif
   do i1=1,mxnpar
      do i2=1,mxnpar
         cov(i1,i2)=0
      enddo
   enddo
   nind=1
   lbg=lptr
   l1=lptr
   call listio(nendf,0,0,a(l1),nb,nw)
   l1=l1+nw
   if (nb.gt.0) then
      if ((l1+nb-1).gt.nwscr) then
         write(strng2,'(''need '',i7,'' words but only '',&
           &i7,'' allocated'')') l1+nb-1,nwscr
         call error('rpxlc2','a array storage exceeded',strng2)
      endif
      do while (nb.ne.0)
         call moreio(nendf,0,0,a(l1),nb,nw)
         l1=l1+nw
      enddo
   endif
   awri=a(lptr)
   arat=awri/(awri+1)
   aw=amassn*awri
   ra=rc1*aw**third+rc2
   ral=ra
   apl=ap

   !--number of resonances (nrsa in endf manual)
   nrb=nint(a(lbg+5))
   l3=lbg

   !--pack uncertainties of selected parameters into the diagonal
   mm=0
   do n2=1,nrb
      l3=l3+12
      do m=1,5
        mm=mm+1
        ii=l3+mpid(m)-1
        cov(mm,mm)=a(ii)
      enddo
   enddo

   !--repack the resonance parameters, without uncertainties,
   !--into the work array.
   l3=lbg+6
   l2=lbg+6
   do n2=1,nrb
      do n3=1,6
         a(l3+n3-1)=a(l2+n3-1)
      enddo
      l3=l3+6
      l2=l2+12
   enddo
   lptr=l1

   !--read the correlation matrix in compact representation and
   !--expand to the full covariance matrix
   call contio(nendf,0,0,a(l3),nb,nw)
   ndigit=l1h
   if (ndigit.lt.2.or.ndigit.gt.6) then
     if (ndigit.eq.0) then
       ndigit=2
       call mess('rpxlc2','ndigit from file is zero'&
                 ,'reset to default, ndigit=2')
     else
       call error('rpxlc2','illegal value of ndigit',' ')
     endif
   endif
   nnn=l2h
   nm =n1h
   nx =n2h

   mpar=nnn/nrb
   if (mpar.ne.5) then
      mm=0
      do nr=1,nrb
         mbase=5*(nr-1)
         do m=1,mpar
            mm=mm+1
            mmm=mbase+m
            cov(mm,mm)=cov(mmm,mmm)
         enddo
      enddo
   endif

   if (nm.ne.0) then
      do n2=1,nm
         nw=ndigit
         fd=10**ndigit
         call intgio(nendf,0,0,a(l3),nb,nw)
         nn1=nint(a(l3  ))
         nn2=nint(a(l3+1))
         nn2p=nn2-1
         do n3=3,nw
            nn2p=nn2p+1
            if (nn2p.ge.nn1) exit
            std1=cov(nn2p,nn2p)
            std2=cov(nn1,nn1)
            l2=l3-1+n3
            if (nint(a(l2)).gt.0)then
               cov(nn2p,nn1)=((a(l2)+half)/fd)*std1*std2
            else if (nint(a(l2)).lt.0) then
               cov(nn2p,nn1)=(-(-a(l2)+half)/fd)*std1*std2
            endif
            cov(nn1,nn2p)=cov(nn2p,nn1)
         enddo
      enddo
   endif

   !--square the diagonal terms to get the variance
   npar=nrb*mpar
   do n1=1,npar
      cov(n1,n1)=cov(n1,n1)*cov(n1,n1)
   enddo
   lptr=lbg

   return
   end subroutine rpxlc2

   subroutine rpxunr(a,amur,mxlru2,iest,ieed,nwscr)
   !--------------------------------------------------------------------
   ! Unresolved resonance region (lru=2)
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides error
   ! externals
   integer::mxlru2,iest,ieed,nwscr
   real(kr)::a(nwscr),amur(3,mxlru2)
   ! internals
   integer::nb,nw,l1,l2,l3,nl,ig,i,j,ig2,ii,igind,njs,inow
   integer::loop,loopn,l0
   integer,parameter::maxb=4000
   integer,parameter::mxnpar=100
   integer,parameter::maxe=600000
   real(kr)::e1,ebc,sfac,s,tmp,bb
   real(kr)::sig1(4)
   real(kr),dimension(:,:),allocatable::sig
   real(kr),dimension(:,:),allocatable::gsigr
   real(kr),dimension(:,:),allocatable::gsigp
   real(kr),dimension(:,:),allocatable::cov
   real(kr),dimension(:,:,:),allocatable::sens
   real(kr)::b(maxb)
   character(60)::strng2
   real(kr),parameter::zero=0

   allocate(sig(maxe,5))
   allocate(gsigr(4,ngmax))
   allocate(gsigp(4,ngmax))
   allocate(cov(mxnpar,mxnpar))
   allocate(sens(4,mxnpar,ngmax))
   sig=0.
   gsigr=0.
   gsigp=0.
   cov=0.
   sens=0.

   write(*,*)'Unresolved resonance energy range.'
   l1=lptr
   do nl=1,nls
      call listio(nendf,0,0,a(l1),nb,nw)
      l1=l1+nw
      do while (nb.gt.0)
         call moreio(nendf,0,0,a(l1),nb,nw)
         l1=l1+nw
      enddo
   enddo
   call listio(nendf,0,0,a(l1),nb,nw)
   l2=l1+nw
   do while (nb.gt.0)
      call moreio(nendf,0,0,a(l2),nb,nw)
      l2=l2+nw
   enddo

   mpar=nint(a(l1+2))
   npar=nint(a(l1+5))
   if (npar+1.gt.mxnpar) then
      write(strng2,'(''npar='',i8,'' +1 >  mxnpar='',i8)') npar,mxnpar
      call error('rpxunr','storage exceeded (lru=2).',strng2)
   endif

   do ig=1,ngn
      do i=1,npar
         do j=1,4
            sens(j,i,ig)=0
         enddo
      enddo
   enddo

   njs=0
   inow=6
   l0=l1-lptr+6
   l2=l0+1

   do 850 loop=1,npar+1
      do i=1,l0
        b(i)=a(lptr+i-7)
      enddo
      if (loop.eq.1) go to 860
      loopn=mod(loop-1,mpar)
      if (loopn.eq.1.or.mpar.eq.1) then
         if (njs.eq.0) then
            njs=nint(b(inow+6))
         else
            njs=njs-1
         endif
         inow=inow+6
         l2=l2+1
         b(l2)=b(inow+1)
         b(inow+1)=b(inow+1)*1.01e0_kr
      else if (loopn.eq.2.or.(mpar.eq.2.and.loopn.eq.0)) then
         l2=l2+1
         b(l2)=b(inow+3)
         b(inow+3)=b(inow+3)*1.01e0_kr
      else if (loopn.eq.3.or.(mpar.eq.3.and.loopn.eq.0)) then
         l2=l2+1
         b(l2)=b(inow+4)
         b(inow+4)=b(inow+4)*1.01e0_kr
      else if (loopn.eq.4.or.(mpar.eq.4.and.loopn.eq.0)) then
         if (lfw.eq.1) then
            l2=l2+1
            b(l2)=b(inow+5)
            b(inow+5)=b(inow+5)*1.01e0_kr
         else if (lfw.eq.0) then
            l2=l2+1
            b(l2)=b(inow+6)
            b(inow+6)=b(inow+6)*1.01e0_kr
         endif
      else if (loopn.eq.5.or.(mpar.eq.5.and.loopn.eq.0)) then
         l2=l2+1
         b(l2)=b(inow+6)
         b(inow+6)=b(inow+6)*1.01e0_kr
      endif
      if (loopn.eq.0.and.njs.eq.1) then
         inow=inow+6
         njs=0
      endif
  860 continue
      e1=elg
      ii=0
      go to 880

  870 continue
      e1=e1*1.015e0_kr
      ebc=e1/1.015e0_kr
      if (ebc.lt.elr.and.e1.gt.elr) e1=elr
      if (ebc.lt.ehr.and.e1.gt.ehr) e1=ehr
  880 continue
      if (e1.gt.ehg) e1=ehg
      if (e1.ge.elr.and.e1.le.ehr) then
         call ggunr1(e1,sig1,b,amur,mxlru2)
      else
         do i=1,4
            sig1(i)=0
         enddo
      endif
      ii=ii+1
      if (ii.gt.maxe) call error('rpxunr',&
        'number of pointwise xsec of resonance exceeded.',&
        'please increase the maxe parameter.')
      do i=1,4
         sig(ii,i)=sig1(i)
      enddo
      sig(ii,5)=e1
      if (e1.ge.ehg) go to 890
      go to 870
  890 continue
      if (loop.eq.1) then
         call rpxgrp(ngn,egn,sig,ii,gsigr,a,nwscr)
      else
         call rpxgrp(ngn,egn,sig,ii,gsigp,a,nwscr)

         !--sensitivity calculation
         do ig=iest,ieed
            do j=1,4
               sfac=gsigr(j,ig)
               i=loop-1
               if (b(l0+1+i).ne.zero) then
                  s=gsigp(j,ig)-sfac
                  s=100*s/b(l0+1+i)
                  if (abs(s).ge.1.e-10_kr) then
                     sens(j,i,ig)=s*cflx(ig)*abn
                  endif
               endif
            enddo
         enddo

      endif
  850 continue

   l2=l0+1
   l3=l1+5
   do i=1,npar
      do j=i,npar
         l3=l3+1
         bb=b(l2+i)*b(l2+j)
         tmp=a(l3)*bb
         cov(i,j)=tmp
         cov(j,i)=tmp
      enddo
   enddo

   igind=0
   do ig=1,ngn
      do ig2=ig,ngn
         igind=igind+1
         if (ig.ge.iest.and.ig.le.ieed.and.&
            ig2.ge.iest.and.ig2.le.ieed) then
            do i=1,npar
               do j=1,npar
                  if (cov(i,j).eq.zero) cycle
                  uff(igind)=uff(igind)+cov(i,j)*sens(3,i,ig)*sens(3,j,ig2)
                  ugg(igind)=ugg(igind)+cov(i,j)*sens(4,i,ig)*sens(4,j,ig2)
                  uee(igind)=uee(igind)+cov(i,j)*sens(2,i,ig)*sens(2,j,ig2)
                  utt(igind)=utt(igind)+cov(i,j)*sens(1,i,ig)*sens(1,j,ig2)
               enddo
            enddo
         endif
         if (ig.gt.nresg) nresg=ig
      enddo
   enddo

   igind=0
   do ig =1,ngn
      do ig2=1,ngn
         igind=igind+1
         do i=1,npar
            if (sens(1,i,ig).eq.zero.and.sens(2,i,ig).eq.zero.and.&
              sens(3,i,ig).eq.zero.and.sens(4,i,ig).eq.zero) cycle
            do j=1,npar
               if (cov(i,j).eq.zero) cycle
               uef(igind)=uef(igind)+cov(i,j)*sens(2,i,ig)*sens(3,j,ig2)
               ueg(igind)=ueg(igind)+cov(i,j)*sens(2,i,ig)*sens(4,j,ig2)
               ufg(igind)=ufg(igind)+cov(i,j)*sens(3,i,ig)*sens(4,j,ig2)
            enddo
         enddo
      enddo
   enddo

   ifunrs=1
   write(*,*)'... ended.'
   deallocate(sig)
   deallocate(gsigr)
   deallocate(gsigp)
   deallocate(cov)
   deallocate(sens)

   return
   end subroutine rpxunr

   subroutine rpendf(ii,npnls,valspi,a,nwscr,sig,eres,b,maxb)
   !--------------------------------------------------------------------
   ! Calculation of pointwise cross section in Lcomp1 or 2
   !--------------------------------------------------------------------
   use util ! provides sigfig,error
   ! externals
   integer::ii,npnls,nwscr,maxb
   integer,parameter::maxe=600000
   real(kr)::valspi,a(nwscr),sig(maxe,5),eres,b(maxb)
   ! internals
   integer::i
   real(kr)::e1,elb1,elu1,elb2,elu2,elb3,elu3,e2,ebc
   real(kr)::sig1(4)
   character(60)::strng2
   real(kr),parameter::zero=0

   e1=elg
   ii=0

   elb1=0.9e0_kr*eres
   elu1=1.1e0_kr*eres
   elb2=0.8e0_kr*eres
   elu2=1.2e0_kr*eres
   elb3=0.7e0_kr*eres
   elu3=1.3e0_kr*eres

  520 continue
   e1=sigfig(e1,8,0)
   if (e1.gt.ehg) e1=ehg
   if (e1.ge.elr.and.e1.le.ehr) then
      rmc_pt=ii+1  ! (DLA, IAEA, 2 Dec 2026)
      if (lrf.eq.3) then
         call ggrmat(e1,sig1,b(1),npnls,valspi)
      else if (lrf.eq.2) then
         call ggmlbw(e1,sig1,b(1))
      else if (lrf.eq.1) then
         ! (DLA, IAEA, 2 Dec 2026) slbw was missing: sig1 was not set
         call ggslbw(e1,sig1,b(1))
         ! (DLA, IAEA, 3 Dec 2026) the slbw elastic can be negative; reconr
         ! (emerge) replaces an elastic cross section below 1e-8 b by
         ! 1e-8 b, so it is done here too (the total adjusted), for the
         ! sensitivities to be consistent with the pendf (no real slbw
         ! files known; found with a synthetic slbw version of
         ! ENDF/B-VIII.1 Ti-46)
         if (sig1(2).lt.1.e-8_kr) then
            sig1(1)=sig1(1)-sig1(2)+1.e-8_kr
            sig1(2)=1.e-8_kr
         endif
      else
         write(strng2,'(''lrf='',i3)') lrf
         call error('rpendf','lrf not coded',strng2)
      endif
   else
      do i=1,4
         sig1(i)=0
      enddo
   endif

   ii=ii+1
   if (ii.gt.maxe) call error('rpendf',&
     'number of pointwise xsec of resonance exceeded.',&
     'please increase the maxe parameter.')

   do i=1,4
      sig(ii,i)=sig1(i)
   enddo
   sig(ii,5)=e1

   if (e1.lt.ehg) then
      if (eres.lt.zero) then
         e2=1+5*(eskip1-1)
      else
         if (e1.lt.0.1e0_kr) then
            e2=eskip4
         else if (e1.gt.elb1.and.e1.lt.elu1) then
            e2=eskip1
         else if (e1.gt.elb2.and.e1.lt.elu2) then
            e2=eskip2
         else if (e1.gt.elb3.and.e1.lt.elu3) then
            e2=eskip3
         else
            e2=1.02e0_kr
         endif
         ! (DLA, IAEA, 3 Dec 2026) within 20 total widths of the resonance
         ! the step is at most gamma/50 (the relative steps above gave less
         ! than one point per width for narrow resonances at high energy);
         ! not below 2e-7*e, the resolution of the 8-digit grid (sigfig)
         if (rgam.gt.zero.and.abs(e1-eres).lt.20*rgam) then
            e2=min(e2,1+rgam/(50*e1))
            e2=max(e2,1+2.e-7_kr)
         endif
      endif
      ebc=e1
      e1=e1*e2
      if (ebc.lt.elr.and.e1.gt.elr) e1=elr
      if (ebc.lt.ehr.and.e1.gt.ehr) e1=ehr
      go to 520
   endif

   return
   end subroutine rpendf

   subroutine rpx32t
   !--------------------------------------------------------------------
   ! mf32: factors sig_g(tempin)/sig_g(tlow), errorj method (rpxlc0,
   ! rpxlc12: fct32(j,ig), j = 2 elastic, 3 fission, 4 capture) and
   ! sammy method (rpxsamm: fcm32(n,ig) for the reactions mts(n)),
   ! tlow the lowest temperature of matd on the tape used (gendf ngout
   ! if given, else pendf npend), both from that tape at infinite
   ! dilution (DLA, IAEA, 1 Dec 2026).
   !
   ! errorr gives mf32 relative covariances at 0 K (tlow): the
   ! sensitivities are 0 K derivatives, not Doppler broadened, so at
   ! tempin they are approximate in the groups where sig(T)/sig(tlow)
   ! differs from 1 (counted in a message).  The physical relative
   ! sensitivity at tempin (broadened derivative) is not computed; in
   ! those groups the former dsig(0 K)/sig(T) was not better (it can be
   ! wrong in either direction), it only depended on tempin.
   !
   ! The group sensitivities are 0 K derivatives of the mf2 cross
   ! sections, and covout divides the covariance by the cross sections
   ! at tempin, so the relative sensitivity was dsig_g(0 K)/sig_g(T).
   ! Multiplied by fct32 it is dsig_g(0 K)/sig_g(0 K): the 0 K relative
   ! sensitivity (background included), as the sammy method does
   ! ("adjust to groupr cross sections" in rpxsamm).  With tempin=tlow
   ! fct32=1 (lanl values).  The sensitivities themselves are not
   ! Doppler broadened: the groups where sig(T)/sig(tlow) differs from
   ! 1 by more than 1 % are counted in a message.  Without 0 K data
   ! tlow is the lowest temperature on the tape, with a message.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides mess
   ! internals
   integer::ig,j,n1,ifl,ift,nl,n
   real(kr)::tlow,r,rmx,emx
   integer,dimension(:),allocatable::mtl
   real(kr),dimension(:,:),allocatable::sgt,sgl
   character(60)::strng1,strng2
   character(8)::cmt(4)=(/'total   ','elastic ','fission ','capture '/)
   character(5)::ctp
   real(kr),parameter::small=1.e-2_kr
   real(kr),parameter::zero=0

   fct32=1
   call tlo32(tlow)
   if (tlow.lt.zero) return
   if (tlow.gt.0.1e0_kr) then
      ctp='pendf'
      if (ngout0.ne.0) ctp='gendf'
      write(strng1,'(''mf32: no 0 K on the '',a,'' tape, lowest t='',&
        &1p,e10.3,'' K'')') ctp,tlow
      call mess('rpx32t',strng1,&
        'reference for the 0 K mf2 sensitivities (approximate)')
   endif
   if (abs(tempin-tlow).le.max(0.1e0_kr,tempin/10000)) then
      if (tlow.gt.0.1e0_kr) call mess('rpx32t',&
        'mf32: 0 K sensitivities with sig(tempin), no 0 K data to',&
        'check them: questionable in fine groups (doppler)')
      return
   endif
   ! list: the nmt reactions (sammy method, fcm32) and 2, 18, 102
   ! (errorj method, fct32)
   nl=nmt+3
   allocate(mtl(nl))
   do n=1,nmt
      mtl(n)=mts(n)
      if (mats(n).ne.0) mtl(n)=-1
   enddo
   mtl(nmt+1)=2
   mtl(nmt+2)=18
   mtl(nmt+3)=102
   allocate(sgt(nl,ngn),sgl(nl,ngn))
   call sg32(tempin,nl,mtl,sgt,ift)
   call sg32(tlow,nl,mtl,sgl,ifl)
   if (ift.eq.0.or.ifl.eq.0) then
      call mess('rpx32t','mf32: temperatures not found,',&
        'no sig(tempin)/sig(tlow) factor')
      deallocate(sgt,sgl,mtl)
      return
   endif
   do ig=1,ngn
      do n=1,nmt
         if (sgt(n,ig).gt.zero.and.sgl(n,ig).gt.zero)&
           fcm32(n,ig)=sgt(n,ig)/sgl(n,ig)
      enddo
   enddo
   write(nsyso,'(/'' mf32: relative covariances at 0 K (tlow), group'',&
     &'' sensitivities scaled by sig_g(tempin)/sig_g(tlow), tempin='',&
     &1p,e10.3,'' K, tlow='',e10.3,'' K''/''  group  lower energy'',&
     &3(5x,a8))') tempin,tlow,&
     (cmt(j),j=2,4)
   do ig=1,ngn
      do j=2,4
         if (sgt(nmt+j-1,ig).gt.zero.and.sgl(nmt+j-1,ig).gt.zero)&
           fct32(j,ig)=sgt(nmt+j-1,ig)/sgl(nmt+j-1,ig)
      enddo
      if (abs(fct32(2,ig)-1).gt.1.e-6_kr.or.abs(fct32(3,ig)-1).gt.1.e-6_kr&
        .or.abs(fct32(4,ig)-1).gt.1.e-6_kr)&
        write(nsyso,'(i7,1p,e14.5,0p,3f13.6)') ig,egn(ig),(fct32(j,ig),j=2,4)
   enddo
   n1=0
   rmx=0
   emx=0
   do ig=1,ngn
      r=max(abs(fct32(2,ig)-1),abs(fct32(3,ig)-1),abs(fct32(4,ig)-1))
      if (r.gt.small) n1=n1+1
      if (r.gt.rmx) then
         rmx=r
         emx=egn(ig)
      endif
   enddo
   if (n1.gt.0) then
      write(strng1,'(''mf32:'',i5,'' groups with |sig(T)/sig(tlow)-1|'',&
        &''>1%, max'',f8.1,''%'')') n1,100*rmx
      write(strng2,'(''at'',1p,e10.3,'' eV: 0 K sensitivities, cov.'',&
        &'' approximate'')') emx
      call mess('rpx32t',strng1,strng2)
   endif
   deallocate(sgt,sgl,mtl)
   return
   end subroutine rpx32t

   subroutine tlo32(tlow)
   !--------------------------------------------------------------------
   ! Lowest temperature of matd on the gendf tape ngout0 (if given)
   ! or on the pendf tape npend; -1 if none (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   real(kr)::tlow
   ! internals
   integer::nb,nw
   real(kr),dimension(:),allocatable::scr

   tlow=-1
   allocate(scr(2*npage+50))
   if (ngout0.ne.0) then
      call repoz(ngout0)
      call tpidio(ngout0,0,0,scr,nb,nw)
      call contio(ngout0,0,0,scr,nb,nw)
      do while (math.ne.-1)
         if (math.eq.matd) then
            call listio(ngout0,0,0,scr,nb,nw)
            if (tlow.lt.0.or.scr(1).lt.tlow) tlow=scr(1)
            call tomend(ngout0,0,0,scr)
         else if (math.ne.0) then
            call tomend(ngout0,0,0,scr)
         endif
         call contio(ngout0,0,0,scr,nb,nw)
      enddo
   else if (npend.ne.0) then
      call repoz(npend)
      call findf(matd,1,0,npend)
      call contio(npend,0,0,scr,nb,nw)
      do while (math.eq.matd)
         if (iverf.ge.5) call contio(npend,0,0,scr,nb,nw)
         if (iverf.ge.6) call contio(npend,0,0,scr,nb,nw)
         call hdatio(npend,0,0,scr,nb,nw)
         if (tlow.lt.0.or.c1h.lt.tlow) tlow=c1h
         call tomend(npend,0,0,scr)
         call contio(npend,0,0,scr,nb,nw)
      enddo
   endif
   deallocate(scr)
   return
   end subroutine tlo32

   subroutine sg32(temp,nl3,mtl,sg,ifound)
   !--------------------------------------------------------------------
   ! Infinitely dilute user-group cross sections sg(j,ig) of the
   ! reactions mtl(j), j=1..nl3, of matd at temperature temp: from the gendf
   ! tape ngout0 (flux-weighted collapse, lethargy fractions for gendf
   ! groups not aligned with the user ones) or from the pendf tape
   ! (errorr weight function, 4-point gauss between the pendf points
   ! and the weight steps).  ifound=0 if temp is not on the tape
   ! (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::ifound,nl3,mtl(nl3)
   real(kr)::temp,sg(nl3,ngn)
   ! internals
   integer::jj
   real(kr),dimension(:),allocatable::sgo
   integer::nb,nw,j,ig,jg,k,nl,nz,ntw,ngg,ngd,nr,np,idis,ip,ir,law,ks,kk
   real(kr)::x,e,en,ef,ulo,uhi,wk,s,phi,wtf,el,eh,f,fl,c2
   real(kr)::xg(4),wg(4)
   real(kr),dimension(:),allocatable::scr,eg,big
   real(kr),dimension(:,:),allocatable::fn,fd
   integer,dimension(:),allocatable::nbs,jns
   real(kr),dimension(:),allocatable::es,ss
   real(kr),parameter::up=1.000000001e0_kr
   real(kr),parameter::zero=0

   sg=0
   ifound=0
   allocate(scr(2*npage+50))
   if (ngout0.ne.0) then
      !--gendf tape
      allocate(fn(nl3,ngn),fd(nl3,ngn))
      fn=0
      fd=0
      call repoz(ngout0)
      call tpidio(ngout0,0,0,scr,nb,nw)
      call contio(ngout0,0,0,scr,nb,nw)
      do while (math.ne.-1.and.ifound.eq.0)
         if (math.eq.matd) then
            nz=l2h
            ntw=n2h
            allocate(big(200000))
            call listio(ngout0,0,0,big,nb,nw)
            k=nw
            do while (nb.ne.0)
               call moreio(ngout0,0,0,big(k+1),nb,nw)
               k=k+nw
            enddo
            if (abs(big(1)-temp).le.max(0.1e0_kr,temp/10000)) then
               ifound=1
               ngd=nint(big(3))
               allocate(eg(ngd+1))
               do jg=1,ngd+1
                  eg(jg)=big(6+ntw+nz+jg)
               enddo
            endif
            deallocate(big)
            if (ifound.eq.0) call tomend(ngout0,0,0,scr)
         else if (math.ne.0) then
            call tomend(ngout0,0,0,scr)
         endif
         if (ifound.eq.0) call contio(ngout0,0,0,scr,nb,nw)
      enddo
      if (ifound.ne.0) then
         call tosend(ngout0,0,0,scr)
         do
            call contio(ngout0,0,0,scr,nb,nw)
            if (math.ne.matd) exit
            if (mfh.eq.0) cycle
            if (mfh.gt.3) exit
            j=0
            if (mfh.eq.3) then
               do jj=1,nl3
                  if (mtl(jj).eq.mth) j=jj
               enddo
            endif
            if (j.eq.0) then
               call tosend(ngout0,0,0,scr)
               cycle
            endif
            nl=l1h
            nz=l2h
            do
               call listio(ngout0,0,0,scr,nb,nw)
               jg=n2h
               phi=scr(7)
               s=scr(7+nl*nz)
               el=eg(jg)
               eh=eg(jg+1)
               do ig=1,ngn
                  ulo=max(el,egn(ig))
                  uhi=min(eh,egn(ig+1))
                  if (uhi.le.ulo) cycle
                  f=log(uhi/ulo)/log(eh/el)
                  fn(j,ig)=fn(j,ig)+f*phi*s
                  fd(j,ig)=fd(j,ig)+f*phi
               enddo
               if (jg.eq.ngd) exit
            enddo
            call tosend(ngout0,0,0,scr)
         enddo
         do ig=1,ngn
            do j=1,nl3
               if (fd(j,ig).gt.zero) sg(j,ig)=fn(j,ig)/fd(j,ig)
            enddo
         enddo
         call cpy32
         deallocate(eg)
      endif
      deallocate(fn,fd)
   else if (npend.ne.0) then
      !--pendf tape
      call repoz(npend)
      call findf(matd,1,0,npend)
      call contio(npend,0,0,scr,nb,nw)
      do while (math.eq.matd)
         if (iverf.ge.5) call contio(npend,0,0,scr,nb,nw)
         if (iverf.ge.6) call contio(npend,0,0,scr,nb,nw)
         call hdatio(npend,0,0,scr,nb,nw)
         if (abs(c1h-temp).le.max(0.1e0_kr,temp/10000)) then
            ifound=1
            exit
         endif
         call tomend(npend,0,0,scr)
         call contio(npend,0,0,scr,nb,nw)
      enddo
      if (ifound.ne.0) then
         call gauleg(4,xg,wg)
         call tosend(npend,0,0,scr)
         do
            call contio(npend,0,0,scr,nb,nw)
            if (math.ne.matd) exit
            if (mfh.eq.0) cycle
            if (mfh.gt.3) exit
            j=0
            if (mfh.eq.3) then
               do jj=1,nl3
                  if (mtl(jj).eq.mth) j=jj
               enddo
            endif
            if (j.eq.0) then
               call tosend(npend,0,0,scr)
               cycle
            endif
            call rdtb1(npend,c2,nr,nbs,jns,np,es,ss)
            call tosend(npend,0,0,scr)
            call egtwtf(zero,ef,idis,0,wtf)
            ks=1
            ip=1
            ir=1
            do ig=1,ngn
               ulo=egn(ig)
               uhi=egn(ig+1)
               fl=0
               x=0
               e=ulo
               do while (e.lt.uhi/up)
                  en=uhi
                  do while (ks.le.np)
                     if (es(ks).gt.e*up) exit
                     ks=ks+1
                  enddo
                  if (ks.le.np) en=min(en,es(ks))
                  call egtwtf(e,ef,idis,0,wtf)
                  if (ef.gt.e*up) en=min(en,ef)
                  do kk=1,4
                     f=e+(en-e)*(1+xg(kk))/2
                     wk=wg(kk)*(en-e)/2
                     s=0
                     if (f.ge.es(1).and.f.le.es(np)) then
                        do while (ip.lt.np-1)
                           if (es(ip+1).gt.f) exit
                           ip=ip+1
                        enddo
                        do while (ir.lt.nr)
                           if (ip+1.le.nbs(ir)) exit
                           ir=ir+1
                        enddo
                        law=jns(ir)
                        call terp1(es(ip),ss(ip),es(ip+1),ss(ip+1),f,s,law)
                     endif
                     call egtwtf(f,ef,idis,0,phi)
                     fl=fl+wk*phi
                     x=x+wk*s*phi
                  enddo
                  e=en
               enddo
               if (fl.gt.zero) sg(j,ig)=x/fl
            enddo
         enddo
         if (allocated(es)) deallocate(es,ss,nbs,jns)
         call cpy32
      endif
   endif
   deallocate(scr)
   return

   contains

      subroutine cpy32
      ! the same mt may appear more than once in mtl: copy the values
      ! found (last index) to the other entries
      integer::i1,i2
      do i1=1,nl3
         do i2=1,nl3
            if (i2.ne.i1.and.mtl(i2).eq.mtl(i1).and.mtl(i1).gt.0) then
               if (any(sg(i2,:).ne.zero)) sg(i1,:)=sg(i2,:)
            endif
         enddo
      enddo
      end subroutine cpy32

   end subroutine sg32

   subroutine rdumrd2(matd,nendf,nscr6,a,amur,mxlru2,nwscr)
   !--------------------------------------------------------------------
   ! dummy read the resonance parameters (mf=2)
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides error
   ! externals
   integer::matd,nendf,nscr6,mxlru2,nwscr
   real(kr)::a(nwscr),amur(3,mxlru2)
   ! internals
   integer::indx
   integer::nb,nw,nlru2,ni,ner,ne,nro,nl,njs,nj
   integer::kbk,kps,lbk,ibk,itb  ! (DLA, IAEA, 30 Nov 2026)
   character(60)::strng

   !--read mf=2 (resonance parameters)
   call findf(matd,2,151,nendf)
   call contio(nendf,nscr6,0,a,nb,nw)
   nis=n1h
   nlru2=0
   indx=0
   ebrd=0  ! (DLA, IAEA, 3 Dec 2026)

   !--loop over all isotopes
   do ni=1,nis
      call contio(nendf,nscr6,0,a,nb,nw)
      lfw=l2h
      ner=n1h

      !--loop over all energy ranges
      do ne=1,ner
         indx=indx+1
         call contio(nendf,nscr6,0,a,nb,nw)
         lru=l1h
         lrf=l2h
         nro=n1h
         if (lru.eq.1) ebrd=max(ebrd,c2h)  ! (DLA, IAEA, 3 Dec 2026)
         if (nro.gt.0) call tab1io(nendf,nscr6,0,a,nb,nw)

         !--breit-wigner
         if (lru.eq.1.and.(lrf.eq.1.or.lrf.eq.2)) then
            call contio(nendf,nscr6,0,a,nb,nw)
            nls=n1h
            nlspepi(indx)=nls
            do nl=1,nls
               call listio(nendf,nscr6,0,a,nb,nw)
               do while (nb.gt.0)
                  call moreio(nendf,nscr6,0,a,nb,nw)
               enddo
            enddo

         !--reich-moore
         else if (lru.eq.1.and.lrf.eq.3) then
            call contio(nendf,nscr6,0,a,nb,nw)
            nls=n1h
            nlspepi(indx)=nls
            do nl=1,nls
               call listio(nendf,nscr6,0,a,nb,nw)
               do while (nb.gt.0)
                  call moreio(nendf,nscr6,0,a,nb,nw)
               enddo
            enddo

         !--reich-moore limited
         else if (lru.eq.1.and.lrf.eq.7) then
            call contio(nendf,nscr6,0,a,nb,nw)
            njs=n1h
            call listio(nendf,nscr6,0,a,nb,nw)
            do nj=1,njs
               call listio(nendf,nscr6,0,a,nb,nw)
               kbk=l1h
               kps=l2h
               do while (nb.gt.0)
                  call moreio(nendf,nscr6,0,a,nb,nw)
               enddo
               call listio(nendf,nscr6,0,a,nb,nw)
               do while (nb.gt.0)
                  call moreio(nendf,nscr6,0,a,nb,nw)
               enddo
               ! modified (DLA, IAEA, 30 Nov 2026): the background R-matrix
               ! records of the KBK channels are copied (CONT [0 0 LCH LBK
               ! 0 0], then two TAB1 for LBK=1, one LIST for LBK=2 or 3);
               ! they were left out and rdsammy read past the end of the
               ! copy.  Tabulated phase shifts (KPS>0) are not coded in
               ! samm.  No evaluated file with MF32 (ENDF/B-VIII.1,
               ! JEFF-4.0, JENDL-5) has KBK>0 (only Sr-88 of ENDF/B-VIII.1,
               ! without MF32) or KPS>0: coded as in ENDF-102 (2023)
               ! 2.2.1.6 and the endf-parserpy MF2 recipe, tested with
               ! synthetic files.
               if (kps.gt.0) call error('rdumrd2',&
                 'lrf=7 with kps>0 (tabulated phase shifts)','not coded')
               do ibk=1,kbk
                  call contio(nendf,nscr6,0,a,nb,nw)
                  lbk=l2h
                  if (lbk.eq.1) then
                     do itb=1,2
                        call tab1io(nendf,nscr6,0,a,nb,nw)
                        do while (nb.gt.0)
                           call moreio(nendf,nscr6,0,a,nb,nw)
                        enddo
                     enddo
                  else if (lbk.eq.2.or.lbk.eq.3) then
                     call listio(nendf,nscr6,0,a,nb,nw)
                     do while (nb.gt.0)
                        call moreio(nendf,nscr6,0,a,nb,nw)
                     enddo
                  endif
               enddo
            enddo

         !--unresolved resonance (lrf=1,lfw=0)
         else if (lru.eq.2.and.lrf.eq.1.and.lfw.eq.0) then
            call contio(nendf,nscr6,0,a,nb,nw)
            nls=n1h
            nlspepi(indx)=nls
            do nl=1,nls
               call listio(nendf,nscr6,0,a,nb,nw)
               do while (nb.gt.0)
                  call moreio(nendf,nscr6,0,a,nb,nw)
               enddo
            enddo

         !--unresolved resonance (lrf=1,lfw=1)
         else if (lru.eq.2.and.lrf.eq.1.and.lfw.eq.1) then
            call listio(nendf,nscr6,0,a,nb,nw)
            nls=nint(a(6))
            nlspepi(indx)=nls
            do nl=1,nls
               call contio(nendf,nscr6,0,a,nb,nw)
               njs=n1h
               do nj=1,njs
                  call listio(nendf,nscr6,0,a,nb,nw)
                  do while (nb.gt.0)
                     call moreio(nendf,nscr6,0,a,nb,nw)
                  enddo
               enddo
            enddo

         !--unresolved resonance (lrf=2)
         else if (lru.eq.2.and.lrf.eq.2) then
            call contio(nendf,nscr6,0,a,nb,nw)
            nls=n1h
            nlspepi(indx)=nls
            do nl=1,nls
               call contio(nendf,nscr6,0,a,nb,nw)
               njs=n1h
               do nj=1,njs
                  call listio(nendf,nscr6,0,a,nb,nw)
                  nlru2=nlru2+1
                  amur(1,nlru2)=a(10)
                  amur(2,nlru2)=a(12)
                  amur(3,nlru2)=a(9)
                  do while (nb.gt.0)
                     call moreio(nendf,nscr6,0,a,nb,nw)
                  enddo
               enddo
            enddo
         else
            write(strng,'('' *** lru='',i3,''  lrf='',i3,&
              &'' no coding.'')') lru,lrf
            call error('dumrd2',strng,' ')
         endif
         if (nlru2.gt.mxlru2) call error('dumrd2',&
            'nlru2 was exceeded mxlru2',' ')
      enddo
   enddo

   if (ebrd.gt.6.5e6_kr) ebrd=6.5e6_kr  ! (DLA, IAEA, 3 Dec 2026), as broadr
   return
   end subroutine rdumrd2

   subroutine rpxgrp(igx,egn,sig,ipoint,gsig,a,nwscr)
   !--------------------------------------------------------------------
   ! Convert pointwise cross sections to simplistic groupwise ones
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::igx,ipoint,nwscr
   integer,parameter::maxe=600000
   real(kr)::egn(*),sig(maxe,5),gsig(4,ngmax),a(nwscr)
   !internals
   integer::k,i,i0,ig,lord,idis,j
   real(kr)::sumde,x1,enext,wt1,wt2,de,ebb,ebx,coef,egnt,egnt1
   real(kr)::wt12,wt3,wtr,x2,xr,y1,xx,xl,x12,y2,y3,yr,yl,z1,z2,z3,zr,zl,wtl
   real(kr),parameter::half=0.5e0_kr
   real(kr),parameter::two=2
   real(kr),parameter::six=6
   real(kr),parameter::zero=0
   real(kr),parameter::tolg=1.e-7_kr

   do k=1,igx
      do i=2,4
         gsig(i,k)=0
      enddo
   enddo

   sumde=0
   lord=0
   i0=1
  100 continue
   ! modified (DLA, IAEA, 2 Dec 2026): the first point of rpendf is the
   ! lower bound of a group rounded by sigfig, slightly below it, so it
   ! was not found in that group and the first interval was lost
   ! (numerator and flux): -1.9 % for ENDF/B-VIII.1 Pu-240 in the
   ! VITAMIN-J group 1e-5 - 0.1 eV with 1/E weight.  Rounding tolerance.
   do ig=1,igx
      if (sig(i0,5).ge.egn(ig)*(1-tolg).and.sig(i0,5).lt.egn(ig+1))&
        go to 110
   enddo
   if (i0.lt.ipoint) then
      i0=i0+1
      go to 100
   else
      call error('rxgrpg','i0>ipoint not coded.',' ')
   endif
  110 continue

   x1=0
   call egtwtf(x1,enext,idis,lord,wt1)
   x1=sig(i0,5)
   call egtwtf(x1,enext,idis,lord,wt1)

   !--loop over all pointwise cross sections in a range
   do i=i0+1,ipoint

      wt2=wt1
      x2=x1
      x1=sig(i,5)
      x12=x1-x2
      egnt=egn(ig)
      egnt1=egn(ig+1)
      call egtwtf(x1,enext,idis,lord,wt1)
      if (x1.ge.egnt.and.x1.le.egnt1) then
         de=half*(x1-x2)*(wt1+wt2)
         sumde=sumde+de
         z1=(two*wt1+wt2)*x12/six
         z2=(two*wt2+wt1)*x12/six
         do j=2,4
            y1=sig(i,j)
            y2=sig(i-1,j)
            if (y1.ne.zero.or.y2.ne.zero) then
               xx=y1*z1+y2*z2
               gsig(j,ig)=gsig(j,ig)+xx
            endif
         enddo
         if (x1.eq.egnt1) then
           do j=2,4
             gsig(j,ig)=gsig(j,ig)/sumde
           enddo
           ig=ig+1
           sumde=0
         endif
      else if (x1.gt.egnt1) then
        ebb=egnt1
        ebx=ebb-x2
        wt12=wt1-wt2
        coef=ebx/x12
        wt3=wt2+wt12*ebx/x12
        de=ebx*(wt2+wt3)/2
        sumde=sumde+de
        z2=(two*wt2+wt3)*ebx/six
        z3=(two*wt3+wt2)*ebx/six
        do j=2,4
           y1=sig(i,j)
           y2=sig(i-1,j)
           y3=y2+(y1-y2)*coef
           if (y2.ne.zero.or.y3.ne.zero) then
              xx=y2*z2+y3*z3
              gsig(j,ig)=gsig(j,ig)+xx
           endif
        enddo
        do j=2,4
           gsig(j,ig)=gsig(j,ig)/sumde
        enddo
 1000  continue
        ig=ig+1
        if (x1.gt.egn(ig+1)) then
           xl=egn(ig)
           xr=egn(ig+1)
           ebx=xr-xl
           wtl=wt2+wt12*(xl-x2)/x12
           wtr=wt2+wt12*(xr-x2)/x12
           sumde=ebx*(wtl+wtr)/2
           zl=(2*wtl+wtr)*ebx/six
           zr=(2*wtr+wtl)*ebx/six
           do j=2,4
              yl=y2+(y1-y2)*(xl-x2)/(x1-x2)
              yr=y2+(y1-y2)*(xr-x2)/(x1-x2)
              if (yl.ne.zero.or.yr.ne.zero) then
                 ! (DLA, IAEA, 2 Dec 2026) was yl*zl+yr*zr/sumde
                 gsig(j,ig)=(yl*zl+yr*zr)/sumde
              endif
           enddo
           goto 1000
        else
           ! modified (DLA, IAEA, 2 Dec 2026): weight and cross section
           ! at the lower bound egn(ig) of the group (after groups with
           ! no point they were taken at the first bound crossed), and
           ! the trapezoid weights of the two ends were exchanged
           ! (y1 had 2*wt3+wt1, y3 had 2*wt1+wt3)
           coef=(egn(ig)-x2)/x12
           wt3=wt2+wt12*coef
           ebx=x1-egn(ig)
           de=ebx*(wt3+wt1)/2
           sumde=de
           z1=(two*wt3+wt1)*ebx/six
           z3=(two*wt1+wt3)*ebx/six
           do j=2,4
              y1=sig(i,j)
              y2=sig(i-1,j)
              y3=y2+(y1-y2)*coef
              if (y3.ne.zero.or.y1.ne.zero) then
                 xx=y3*z1+y1*z3
                 gsig(j,ig)=gsig(j,ig)+xx
              endif
           enddo
        endif
      endif
   enddo

   !--calculate group total cross section
   do k=1,igx
      gsig(1,k)=gsig(2,k)+gsig(3,k)+gsig(4,k)
   enddo

   return
   end subroutine rpxgrp

   subroutine rpxgrx(igx,egn,sig,ipoint,gsig,a,nwscr)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): group averages of the errorj mf32
   ! derivatives (rpxlc0, rpxlc12): rpxgrp (0 K, default) or, with
   ! ndop>0 (card 3), rpxgrd (doppler broadened to tempin).
   !--------------------------------------------------------------------
   ! externals
   integer::igx,ipoint,nwscr
   integer,parameter::maxe=600000
   real(kr)::egn(*),sig(maxe,5),gsig(4,ngmax),a(nwscr)
   if (ndop.gt.0) then
      call rpxgrd(igx,egn,sig,ipoint,gsig)
   else
      call rpxgrp(igx,egn,sig,ipoint,gsig,a,nwscr)
   endif
   return
   end subroutine rpxgrx

   subroutine rpxgrd(igx,egn,sig,ipoint,gsig)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): doppler-broadened group averages of
   ! the 0 K pointwise derivatives y(E') of rpendf (errorj method):
   !   gsig_g = int W_g(E') y(E') dE' / int_g phi(E) dE,
   !   W_g(E') = int_g phi(E) K(E,E') dE,
   ! K the free-gas kernel of broadr (sigma1), exact at all energies:
   !   K(E,E') dE' = sqrt(a/pi) x/(2E) [exp(-a(x-y)^2)-exp(-a(x+y)^2)] dE'
   ! with x=sqrt(E'), y=sqrt(E), a=awr/(bk*tempin).  This is the adjoint
   ! of the broadening of each derivative: the group average at tempin
   ! of the broadened derivative, with the cost of one set of weights
   ! W_g per energy grid (cached: the grid of rpendf depends only on the
   ! resonance, the same for all its parameters).  Grid: the rpendf
   ! points, points at -ndop..ndop doppler widths (step 1/4) around
   ! each group bound (width 1/sqrt(a) in sqrt(E)) and at least npg
   ! points in each group; y linear between the rpendf points; trapezoid
   ! in E'.  W_g by 6-point gauss-legendre in y over sub-intervals of
   ! one doppler width, within +-ndop widths of x.  The flux is the
   ! trapezoid of phi on the same grid inside the group.  Groups outside
   ! the range of the rpendf grid are not computed (as in rpxgrp).
   ! Only local variables and the module cache dgr_* are set.
   !--------------------------------------------------------------------
   use physics ! provides bk,pi
   use util ! provides error
   ! externals
   integer::igx,ipoint
   integer,parameter::maxe=600000
   real(kr)::egn(*),sig(maxe,5),gsig(4,ngmax)
   ! internals
   integer::i,j,k,g,m,nb,iq,ns,is,g1,g2,nw,iw,ig0,ig1,idis,lord
   real(kr)::awri,alp,c,sa,e1,en,x,xlo,xhi,ylo,yhi,h,yy,s,w,fsum,key
   real(kr)::eb,f,enext,wt,el,eh,dx,yl,yh
   real(kr),dimension(:),allocatable::ee,tw,phi,den
   integer,dimension(:),allocatable::iord
   real(kr),dimension(6),parameter::gx=(/-0.9324695142031521_kr,&
     -0.6612093864662645_kr,-0.2386191860831969_kr,0.2386191860831969_kr,&
     0.6612093864662645_kr,0.9324695142031521_kr/)
   real(kr),dimension(6),parameter::gw=(/0.1713244923791704_kr,&
     0.3607615730481386_kr,0.4679139345726910_kr,0.4679139345726910_kr,&
     0.3607615730481386_kr,0.1713244923791704_kr/)
   real(kr),parameter::zero=0,half=0.5e0_kr
   integer,parameter::nlowx=80
   real(kr),parameter::rlowx=1.2e0_kr

   do g=1,igx
      do j=1,4
         gsig(j,g)=0
      enddo
   enddo
   if (ipoint.lt.2) return
   awri=awr32
   if (awri.le.zero) call error('rpxgrd','awr not known',' ')
   alp=awri/(bk*tempin)
   sa=1/sqrt(alp)
   c=ndop*sa
   e1=sig(1,5)
   en=sig(ipoint,5)
   key=0
   do i=1,ipoint
      key=key+sig(i,5)*i
   enddo

   !--weights for this grid (cache)
   if (.not.(dgr_n.eq.ipoint.and.dgr_key.eq.key.and.dgr_t.eq.tempin)) then
      if (allocated(dgr_e)) deallocate(dgr_e,dgr_i,dgr_f,dgr_p,dgr_g,&
        dgr_w,dgr_d)
      dgr_n=0
      !--augmented grid
      ig0=0
      ig1=0
      do g=1,igx
         if (egn(g+1).gt.e1.and.egn(g).lt.en) then
            if (ig0.eq.0) ig0=g
            ig1=g
         endif
      enddo
      if (ig0.eq.0) return
      nb=ig1-ig0+2
      m=ipoint+nb*(8*ndop+1)+(ig1-ig0+1)*npg+nlowx
      allocate(ee(m))
      m=0
      ! below the first point the derivative is continued as 1/v to
      ! E'=0, as broadr does with the cross sections (zero when the
      ! resolved range starts above the first point)
      do k=nlowx,1,-1
         m=m+1
         ee(m)=e1*rlowx**(-k)
      enddo
      do i=1,ipoint
         m=m+1
         ee(m)=sig(i,5)
      enddo
      do g=ig0,ig1+1
         eb=egn(g)
         do k=-4*ndop,4*ndop
            x=sqrt(eb)+k*sa/4
            if (x.le.zero) cycle
            if (x*x.le.e1.or.x*x.ge.en) cycle
            m=m+1
            ee(m)=x*x
         enddo
      enddo
      do g=ig0,ig1
         el=max(egn(g),e1)
         eh=min(egn(g+1),en)
         if (eh.le.el) cycle
         do k=1,npg-1
            m=m+1
            ee(m)=el*(eh/el)**(real(k,kr)/npg)
         enddo
         if (egn(g).gt.e1.and.egn(g).lt.en) then
            m=m+1
            ee(m)=egn(g)
         endif
      enddo
      allocate(iord(m))
      call dgsort(ee,m,iord)
      !--unique, keep order
      allocate(tw(m))
      tw(1)=ee(iord(1))
      k=1
      do i=2,m
         if (ee(iord(i)).gt.tw(k)*(1+1.e-12_kr)) then
            k=k+1
            tw(k)=ee(iord(i))
         endif
      enddo
      m=k
      deallocate(ee,iord)
      ! gaps larger than 1 % filled with geometric points (the 1/v-like
      ! derivative between resonances is then kept by the interpolation
      ! below and the trapezoid; broadening must not destroy it)
      k=m
      do i=2,m
         k=k+max(0,ceiling(log(tw(i)/tw(i-1))/log(1.01_kr))-1)
      enddo
      allocate(ee(k))
      k=1
      ee(1)=tw(1)
      do i=2,m
         nb=max(0,ceiling(log(tw(i)/tw(i-1))/log(1.01_kr))-1)
         do j=1,nb
            k=k+1
            ee(k)=tw(i-1)*(tw(i)/tw(i-1))**(real(j,kr)/(nb+1))
         enddo
         k=k+1
         ee(k)=tw(i)
      enddo
      m=k
      deallocate(tw)
      dgr_m=m
      allocate(dgr_e(m),dgr_i(m),dgr_f(m),dgr_p(m+1))
      dgr_e(1:m)=ee(1:m)
      deallocate(ee)
      !--interpolation in the rpendf grid
      j=1
      do k=1,m
         if (dgr_e(k).lt.e1) then
            ! 1/v below the first point: dgr_i=0, factor in dgr_f
            dgr_i(k)=0
            dgr_f(k)=sqrt(e1/dgr_e(k))
            cycle
         endif
         do while (j.lt.ipoint-1.and.sig(j+1,5).lt.dgr_e(k))
            j=j+1
         enddo
         dgr_i(k)=j
         dgr_f(k)=0
         if (sig(j+1,5).gt.sig(j,5))&
           dgr_f(k)=(dgr_e(k)-sig(j,5))/(sig(j+1,5)-sig(j,5))
         if (dgr_f(k).lt.zero) dgr_f(k)=0
         if (dgr_f(k).gt.1) dgr_f(k)=1
      enddo
      !--trapezoid weights and flux
      allocate(tw(m),phi(m),den(igx))
      do k=1,m
         tw(k)=0
         if (k.gt.1) tw(k)=tw(k)+half*(dgr_e(k)-dgr_e(k-1))
         if (k.lt.m) tw(k)=tw(k)+half*(dgr_e(k+1)-dgr_e(k))
         phi(k)=dopwt(dgr_e(k))
      enddo
      den=0
      g=ig0
      do k=1,m-1
         do while (g.lt.ig1.and.egn(g+1).le.dgr_e(k)*(1+1.e-9_kr))
            g=g+1
         enddo
         if (dgr_e(k+1).le.egn(g+1)*(1+1.e-9_kr).and.&
           dgr_e(k).ge.egn(g)*(1-1.e-9_kr)) den(g)=den(g)+&
           half*(dgr_e(k+1)-dgr_e(k))*(phi(k)+phi(k+1))
      enddo
      !--count the weights (groups g1..g2 in the window of each point)
      nw=0
      g1=ig0
      g2=ig0
      do k=1,m
         x=sqrt(dgr_e(k))
         xlo=max(zero,x-c)**2
         xhi=(x+c)**2
         do while (g1.lt.ig1.and.egn(g1+1).le.xlo)
            g1=g1+1
         enddo
         do while (g2.lt.ig1.and.egn(g2+1).lt.xhi)
            g2=g2+1
         enddo
         nw=nw+g2-g1+1
      enddo
      allocate(dgr_g(nw),dgr_w(nw),dgr_d(igx))
      dgr_d(1:igx)=den(1:igx)
      !--weights W_g(E'_k)*tw_k
      iw=0
      g1=ig0
      g2=ig0
      do k=1,m
         dgr_p(k)=iw+1
         x=sqrt(dgr_e(k))
         xlo=max(zero,x-c)**2
         xhi=(x+c)**2
         do while (g1.lt.ig1.and.egn(g1+1).le.xlo)
            g1=g1+1
         enddo
         do while (g2.lt.ig1.and.egn(g2+1).lt.xhi)
            g2=g2+1
         enddo
         do g=g1,g2
            ylo=max(sqrt(egn(g)),x-c)
            yhi=min(sqrt(egn(g+1)),x+c)
            ! (DLA, IAEA, 3 Dec 2026) no broadening above ebrd: the kernel
            ! reaches only energies E below the top of the resolved range,
            ! as in broadr (above it the data are not pointwise 0 K cross
            ! sections: urr averages, smooth or high-resolution data)
            if (ebrd.gt.zero) yhi=min(yhi,sqrt(ebrd))
            s=0
            if (yhi.gt.ylo) then
               ! sub-intervals of at most one doppler width and of
               ! ratio at most 1.25 (phi/y is steep at low energy, e.g.
               ! 1/E weight: 1/y**3)
               ns=max(1,ceiling((yhi-ylo)/sa),&
                 ceiling(log(yhi/ylo)/log(1.25_kr)))
               do is=1,ns
                  yl=ylo+(yhi-ylo)*(is-1)/ns
                  yh=ylo+(yhi-ylo)*is/ns
                  if (yhi/ylo.gt.1.25_kr) then
                     yl=ylo*(yhi/ylo)**(real(is-1,kr)/ns)
                     yh=ylo*(yhi/ylo)**(real(is,kr)/ns)
                  endif
                  h=yh-yl
                  do iq=1,6
                     yy=yl+half*h+half*h*gx(iq)
                     w=exp(-alp*(x-yy)**2)-exp(-alp*(x+yy)**2)
                     s=s+gw(iq)*half*h*dopwt(yy*yy)*w/yy
                  enddo
               enddo
            endif
            iw=iw+1
            dgr_g(iw)=g
            dgr_w(iw)=sqrt(alp/pi)*x*s*tw(k)
         enddo
      enddo
      dgr_p(m+1)=iw+1
      deallocate(tw,phi,den)
      dgr_n=ipoint
      dgr_key=key
      dgr_t=tempin
   endif

   !--group averages of the broadened derivatives
   do k=1,dgr_m
      i=dgr_i(k)
      f=dgr_f(k)
      do iw=dgr_p(k),dgr_p(k+1)-1
         g=dgr_g(iw)
         if (i.eq.0) then
            do j=2,4
               gsig(j,g)=gsig(j,g)+dgr_w(iw)*sig(1,j)*f
            enddo
         else
            ! y*sqrt(E) linear in E between the rpendf points: exact for
            ! a 1/v derivative (wings), as linear where the grid is fine
            do j=2,4
               gsig(j,g)=gsig(j,g)+dgr_w(iw)*&
                 ((1-f)*sig(i,j)*sqrt(sig(i,5))+&
                 f*sig(i+1,j)*sqrt(sig(i+1,5)))/sqrt(dgr_e(k))
            enddo
         endif
      enddo
   enddo
   do g=1,igx
      if (dgr_d(g).gt.zero) then
         do j=2,4
            gsig(j,g)=gsig(j,g)/dgr_d(g)
         enddo
      else
         do j=2,4
            gsig(j,g)=0
         enddo
      endif
      gsig(1,g)=gsig(2,g)+gsig(3,g)+gsig(4,g)
   enddo
   return
   end subroutine rpxgrd

   real(kr) function dopwt(e)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): weight function of errorr at e, for
   ! energies in any order.  Analytic weights: egtwtf (reset before a
   ! lower energy).  Tabulated weights (iwt=1,5,8,9): egtwtf would search
   ! the table from its start at each reset, so the weight is tabulated
   ! once per material on a fine logarithmic grid (ratio 1.0005, 1e-5
   ! eV to 2e7 eV, from egtwtf in increasing order) and interpolated
   ! log-log (lin-lin if a value is zero).
   !--------------------------------------------------------------------
   ! externals
   real(kr)::e
   ! internals
   integer::idis,lord,iwtt,k,n
   real(kr)::enext,wt,z,u,r
   real(kr),save::elast=0
   real(kr),parameter::tlo=1.e-5_kr,thi=2.e7_kr,tr=1.0005e0_kr
   lord=0
   iwtt=iabs(iwt)
   if (iwtt.eq.1.or.iwtt.eq.5.or.iwtt.eq.8.or.iwtt.eq.9) then
      if (.not.dopt_ok) then
         n=ceiling(log(thi/tlo)/log(tr))+1
         if (allocated(dopt_w)) deallocate(dopt_w)
         allocate(dopt_w(n))
         z=0
         call egtwtf(z,enext,idis,lord,wt)
         do k=1,n
            z=tlo*tr**(k-1)
            call egtwtf(z,enext,idis,lord,wt)
            dopt_w(k)=wt
         enddo
         dopt_n=n
         dopt_ok=.true.
         elast=0
      endif
      u=log(max(e,tlo)/tlo)/log(tr)
      k=min(max(int(u)+1,1),dopt_n-1)
      r=u-(k-1)
      if (dopt_w(k).gt.0.and.dopt_w(k+1).gt.0) then
         dopwt=exp((1-r)*log(dopt_w(k))+r*log(dopt_w(k+1)))
      else
         dopwt=(1-r)*dopt_w(k)+r*dopt_w(k+1)
      endif
      return
   endif
   if (e.lt.elast.or.elast.eq.0) then
      z=0
      call egtwtf(z,enext,idis,lord,wt)
   endif
   call egtwtf(e,enext,idis,lord,wt)
   elast=e
   dopwt=wt
   return
   end function dopwt

   subroutine dgsort(x,n,ind)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): index sort (heapsort) of x(1:n)
   !--------------------------------------------------------------------
   ! externals
   integer::n,ind(n)
   real(kr)::x(n)
   ! internals
   integer::i,ir,j,l,it
   real(kr)::q
   do i=1,n
      ind(i)=i
   enddo
   if (n.lt.2) return
   l=n/2+1
   ir=n
   do
      if (l.gt.1) then
         l=l-1
         it=ind(l)
         q=x(it)
      else
         it=ind(ir)
         q=x(it)
         ind(ir)=ind(1)
         ir=ir-1
         if (ir.eq.1) then
            ind(1)=it
            return
         endif
      endif
      i=l
      j=l+l
      do while (j.le.ir)
         if (j.lt.ir) then
            if (x(ind(j)).lt.x(ind(j+1))) j=j+1
         endif
         if (q.lt.x(ind(j))) then
            ind(i)=ind(j)
            i=j
            j=j+j
         else
            j=ir+1
         endif
      enddo
      ind(i)=it
   enddo
   end subroutine dgsort

   subroutine rskiprp(iu,adim,ni,ne,maxad)
   !--------------------------------------------------------------------
   ! Skip to the resonance parameters of subsection requested by ni & ne
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides repoz,error
   ! externals
   integer::iu,ni,ne,maxad
   real(kr)::adim(maxad)
   ! internals
   integer::nis1,ni1,ner1,ne1,lrf1,nl1,nb,nw
   character(60)::strng

   call repoz(iu)
   call contio(iu,0,0,adim,nb,nw)
   nis1=n1h
   do ni1=1,nis1
      call contio(iu,0,0,adim,nb,nw)
      ner1=n1h
      do ne1=1,ner1
         if (ni1.eq.ni.and.ne1.eq.ne) go to 130
         call contio(iu,0,0,adim,nb,nw)
         lrf1=l2h
         if (lrf1.ge.4) then
            write(strng,'(''lrf='',i3)') lrf1
            call error('skiprp','no coding type',strng)
         endif
         call contio(iu,0,0,adim,nb,nw)
         nls1=n1h
         do nl1=1,nls1
            call listio(iu,0,0,adim,nb,nw)
            do while (nb.gt.0)
               call moreio(iu,0,0,adim,nb,nw)
            enddo
         enddo
      enddo
   enddo
  130 continue

   return
   end subroutine rskiprp

   subroutine grpav4(mprint)
   !--------------------------------------------------------------------
   ! Compute the union-group data needed for the covariance of the
   ! elastic mu-bar in the laboratory system (mt251) from mf34/mt2.
   !
   ! rewritten (DLA, IAEA, 30 Nov 2026).  The lanl version took the
   ! legendre coefficients a_l averaged with the flux only (path A,
   ! only for mf4 ltt=1, or ltt=3 above the top group), applied the
   ! cm->lab terms also to mf4 data given in the lab system, set the
   ! negative values to zero, and with a gendf tape (path B) applied
   ! the mf34 relative covariance to the gendf lab mu-bar whatever the
   ! mf34 frame.  Now:
   ! - mf4/mt2 is read for any ltt (rdmf4); in the tabulated range
   !   the moments a_l and the lab mu-bar are integrated over mu
   !   (tabmom), so the mf4 data can be used over the whole range;
   ! - a_l and mu-bar are averaged over each union group with the
   !   weight sigma_el*phi, as groupr mt251 (mubgrp);
   ! - nscr4 receives, for each union group, c_l = U_1l*a_l(cm),
   !   l=1..lmx34 (mf34 in cm), or c_1 = mu-bar(lab) (mf34 in lab);
   !   covcal then builds cov_lab = U cov_cm U^T (all orders and
   !   cross terms), or the lab covariance directly;
   ! - the mean (amul) is the exact lab mu-bar from mf4 (path A), or
   !   the gendf mt251 collapsed to the union grid (path B, nscr5.ne.0);
   !   the mf4 value is kept in amulf for comparison;
   ! - negative a_l and mu-bar are kept (no clipping).
   !--------------------------------------------------------------------
   use mainio ! provide nsyso, nsyse
   use endf ! provides endf routines and variables
   use util ! provide openz,repoz,closz,timer
   ! externals
   integer::mprint
   ! internals
   integer::nb,nw,nwds,i,l,ig,n,n1,n2,n3,n4,nz,ntw,nng,ngg,nmu,lmom,k,kx
   real(kr)::sec,time,dele,emu,els,elo,ehi
   real(kr),dimension(:,:),allocatable::ul
   real(kr)::z(lmxp+10)
   real(kr),dimension(:),allocatable::scr,wj
   real(kr),dimension(:),allocatable::ge,gmu,gels,gscr
   real(kr),dimension(:,:),allocatable::bm,cl
   character*4::tz(20)
   equivalence(tz,z)
   character(66)::text
   character(60)::strng
   real(kr),parameter::elow=1.e-5_kr
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::oneeps=0.99999999_kr
   real(kr),parameter::zero=0

   !--initialize
   if (iread.eq.2) call error('grpav4',&
     'not coded for multimaterial group averaging.',' ')
   call timer(sec)
   write(nsyso,'(/,'' computing multigroup legendre coef.'',&
     &33x,f8.1,''s'')') sec
   call egnwtf
   nwds=npage+50
   allocate(scr(nwds))
   if (abs(egn(1)-elow).le.eps) egn(1)=elow
   call repoz(nendf)
   call findf(matd,1,0,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   za=c1h
   awr=c2h
   mtd=mt34
   ! path B (gendf mt251) only for the elastic (DLA, IAEA, 1 Dec 2026)
   ipb34=0
   if (nscr5.ne.0.and.mt34.eq.2) ipb34=1
   do i=1,nga
      if (iga(i).ne.mt34) then
         write(strng,'("skipping over mf=34, mt=",i3)') iga(i)
         call mess('grpav4',strng,'')
      endif
   enddo

   !--mf4/mt2 data and union-group averages (sigma_el*phi)
   lmom=max(lmx34,1)
   ! (DLA, IAEA, 1 Dec 2026) arrays of an earlier errorr run
   if (allocated(clab34)) deallocate(clab34)
   call rdmf4(lmom)
   allocate(bm(0:lmom+nlab34,nunion))
   allocate(wj(nunion))
   call mubgrp(lmom,bm,wj)
   if (allocated(amul)) deallocate(amul)
   if (allocated(amulf)) deallocate(amulf)
   allocate(amul(nunion))
   allocate(amulf(nunion))
   ! union-group weights int sigma_el*phi dE for covcal, alsigc and
   ! musigc (the same in paths A and B); with npend=0 the gendf
   ! sigma*flux of the union grid is used instead
   if (allocated(wunion)) deallocate(wunion)
   allocate(wunion(nunion))
   do ig=1,nunion
      wunion(ig)=wj(ig)
   enddo
   nnegm=0
   do ig=1,nunion
      amulf(ig)=bm(0,ig)
      amul(ig)=bm(0,ig)
      if (wj(ig).gt.zero.and.bm(0,ig).lt.zero) nnegm=nnegm+1
   enddo

   !--coefficients for covcal
   allocate(cl(lmx34,nunion))
   cl=0
   do ig=1,nunion
      if (lfr34.eq.1) then
         cl(1,ig)=bm(0,ig)
      else if (lct4.eq.1) then
         ! mf34 in cm with mf4 in lab: evaluation issue, see message
         cl(1,ig)=bm(1,ig)
      else if (mt34.eq.2) then
         do l=1,lmx34
            cl(l,ig)=u1m(l)*bm(l,ig)
         enddo
      else
         ! mt51: U_1l depends on E (DLA, IAEA, 1 Dec 2026)
         do l=1,lmx34
            cl(l,ig)=cbm(l,ig)
         enddo
      endif
   enddo

   !--legord>1 (DLA, IAEA, 1 Dec 2026): c(L,k) for the lab moments
   !--L=1..nlab34 (L=1: the mt251 coefficients cl) and the union-group
   !--lab moments (mf4, sigma*phi weighted)
   if (nlab34.gt.0) then
      kx=max(lmx34,nlab34)
      if (.not.allocated(clab34)) then
         allocate(clab34(nlab34,kx,nunion))
         clab34=0
      endif
      if (allocated(mlab34)) deallocate(mlab34)
      allocate(mlab34(nlab34,nunion))
      if (lfr34.eq.2.and.lct4.ne.1.and.mt34.eq.2) then
         allocate(ul(0:nlab34,0:lmx34))
         call ulmex(awr4,nlab34,lmx34,ul)
      endif
      do ig=1,nunion
         do l=1,nlab34
            mlab34(l,ig)=bm(lmom+l,ig)
         enddo
         do k=1,lmx34
            clab34(1,k,ig)=cl(k,ig)
         enddo
         if (lfr34.eq.1.or.lct4.eq.1) then
            ! lab mf34 (or cm mf34 with lab mf4, see message): the
            ! relative covariance of order l applies to a_l(lab)
            do l=2,min(nlab34,lmx34)
               clab34(l,l,ig)=bm(lmom+l,ig)
            enddo
         else if (mt34.eq.2) then
            do l=2,nlab34
               do k=1,lmx34
                  clab34(l,k,ig)=ul(l,k)*bm(k,ig)
               enddo
            enddo
         endif
      enddo
      if (allocated(ul)) deallocate(ul)
   endif

   !--path B: the mean is the gendf mt251 collapsed to the union grid
   if (ipb34.ne.0) then
      write(strng,'("collapsing NGOUT mf=3, mt=251 to the union grid")')
      call mess('grpav4',strng,'')
      call repoz(nscr5)
      call findf(matd,1,0,nscr5)
      allocate(gscr(npage+6))
      call contio(nscr5,0,0,gscr,nb,nwds)
      nz=nint(gscr(4))
      ntw=nint(gscr(6))
      call listio(nscr5,0,0,gscr,nb,nwds)
      nng=nint(gscr(3))
      ngg=nint(gscr(4))
      allocate(ge(nng+1))
      allocate(gmu(nng))
      allocate(gels(nng))
      gmu(1:nng)=0
      gels(1:nng)=0
      n1=7+nz+ntw
      n2=n1+nng
      n3=1
      n4=n3+nng
      if (n2.gt.npage+6) then
          n2=npage+6
          n4=npage-2
      endif
      ge(n3:n4)=gscr(n1:n2)
      do while (nb.ne.0)
         n3=n4+1
         call moreio(nscr5,0,0,gscr,nb,nwds)
         if (n3.gt.nng+1) exit
         if ((n3+nwds-1).lt.nng) then
            n4=n3+nwds-1
            ge(n3:n4)=gscr(1:nwds)
         else
            n4=nng+1
            ge(n3:n4)=gscr(1:(n4-n3+1))
         endif
      enddo
      call findf(matd,3,251,nscr5)
      call contio(nscr5,0,0,gscr,nb,nwds)
      nmu=nint(gscr(6))
      do n=1,nmu
         call listio(nscr5,0,0,gscr,nb,nwds)
         gmu(nint(gscr(6)))=gscr(8)
         gels(nint(gscr(6)))=gscr(9)
      enddo
      n=1
      do ig=1,nunion
         elo=un(ig)
         ehi=un(1+ig)
         do while (ge(n+1)/elo.lt.oneeps)
            n=n+1
         enddo
         dele=min(ge(n+1),ehi)-elo
         emu=dele*gels(n)*gmu(n)
         els=dele*gels(n)
         if (ge(n+1)/ehi.lt.oneeps) then
            n=n+1
            do while(ge(n+1)/ehi.lt.oneeps)
               dele=ge(n+1)-ge(n)
               emu=emu+dele*gels(n)*gmu(n)
               els=els+dele*gels(n)
               n=n+1
            enddo
            dele=ehi-ge(n)
            emu=emu+dele*gels(n)*gmu(n)
            els=els+dele*gels(n)
         endif
         if (els.ne.zero) then
            amul(ig)=emu/els
         else
            amul(ig)=0
         endif
      enddo
      deallocate(gscr,ge,gmu,gels)
   endif

   !--write the union-group coefficients on nscr4
   nscr4=14
   if (nendf.lt.0) nscr4=-nscr4
   call openz(nscr4,1)
   call repoz(nscr4)
   math=0
   mfh=0
   mth=0
   text=' '
   nw=17
   read(text,'(16a4,a2)') (tz(i),i=1,nw)
   call tpidio(0,nscr4,0,z,nb,nw)
   math=matd
   mfh=4
   mth=mtd
   z(1)=za
   z(2)=awr
   z(3)=1
   z(4)=lmx34
   z(5)=0
   z(6)=nunion
   call contio(0,nscr4,0,z,nb,nwds)
   mfh=3
   do ig=1,nunion
      z(1)=0
      z(2)=0
      z(3)=2
      z(4)=0
      z(5)=lmx34+1
      z(6)=ig
      z(7)=wj(ig)
      do l=1,lmx34
         z(7+l)=cl(l,ig)
      enddo
      nwds=lmx34+7
      call listio(0,nscr4,0,z,nb,nwds)
   enddo
   call asend(nscr4,0)
   call afend(nscr4,0)
   call amend(nscr4,0)
   call atend(nscr4,0)

   !--print the union-group values
   if (mprint.ne.0) then
      call timer(time)
      write(nsyso,'(/'' union-group data for mt'',i3,'' (sigma*phi'',&
        &'' weighted, mt'',i3,'')'',19x,f8.1,''s''/&
        &''  group   lower energy   mu-bar(lab)    mean used'',&
        &''      c_1 ... c_l'')') mto34,mt34,time
      do ig=1,nunion
         write(nsyso,'(i6,1p,3e15.6,(t62,3e14.6))') ig,un(ig),&
           amulf(ig),amul(ig),(cl(l,ig),l=1,lmx34)
      enddo
   endif

   !--summary of frames, paths and approximations
   call msg34

   !--grpav4 is finished.
   deallocate(scr,bm,wj,cl)
   if (allocated(cbm)) deallocate(cbm)
   if (allocated(eleg)) deallocate(eleg)
   if (allocated(etab)) deallocate(etab)
   if (allocated(mleg)) deallocate(mleg)
   if (allocated(mtab)) deallocate(mtab)
   if (allocated(iga))  deallocate(iga)
   call timer(sec)
   write(nsyso,'(/,'' legendre group averaging completed'',34x,f8.1,''s'',/)')&
     sec
   if (nsyse.gt.0) write(nsyse,'(/,'' legendre group averaging completed'',34x,&
     &f8.1,''s'',/)') sec
   return
   end subroutine grpav4

   subroutine msg34
   !--------------------------------------------------------------------
   ! Write the mf34/mt251 summary: frames of mf4 and mf34, path used
   ! and approximations (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso,nsyse
   ! internals
   integer::l,nlu,iu
   character(4)::hfr(0:2)=(/'as4 ','lab ','cm  '/)
   real(kr),parameter::zero=0

   do iu=1,2
      if (iu.eq.1) nlu=nsyso
      if (iu.eq.2) nlu=nsyse
      if (nlu.le.0) cycle
      ! mt34/mto34 (DLA, IAEA, 1 Dec 2026)
      write(nlu,'(/'' mf34/mt'',i2.2,'' -> mt'',i3,'' (mu-bar of mt'',&
        &i2,'', laboratory system)'')') mt34,mto34,mt34
      if (mt34.ne.2) write(nlu,'(''   level .............. qi='',&
        &1p,e12.5,'' eV; cm->lab mass ratio a(E)=awr*sqrt(1+'',&
        &''(awr+1)*qi/(awr*E))'')') q34
      if (iso4.eq.1) then
         write(nlu,'(''   mf4/mt'',i2.2,'' ........... isotropic, lct='',&
           &i1,'' ('',a,'')'')') mt34,lct4,trim(hfr(min(max(lct4,0),2)))
      else
         write(nlu,'(''   mf4/mt'',i2.2,'' ........... ltt='',i1,&
           &'', lct='',i1,'' ('',a,'')'')') mt34,ltt4,lct4,&
           trim(hfr(min(max(lct4,0),2)))
      endif
      if (ne41.gt.0) write(nlu,'(''                        legendre  '',&
        &1p,e11.4,'' to'',e11.4,'' eV ('',i5,'' energies)'')')&
        eleg(1),eleg(ne41),ne41
      if (ne42.gt.0) write(nlu,'(''                        tabulated '',&
        &1p,e11.4,'' to'',e11.4,'' eV ('',i5,'' energies)'')')&
        etab(1),etab(ne42),ne42
      write(nlu,'(''   mf34/mt'',i2.2,'' .......... nl='',i2,&
        &'', lct(1,1)='',i1,'' -> '',a)') mt34,nl34,lct11,trim(hfr(lfr34))
      if (lctlo.ne.lcthi) write(nlu,'(''                        warning:'',&
        &'' the l,l1>=1 sub-subsections are given in lab and cm;'',&
        &'' blocks in another frame than (1,1) are ignored'')')
      if (lfr34.eq.2.and.lct4.ne.1) then
         write(nlu,'(''   covariance ......... cov_lab = U cov_cm U^t,'',&
           &'' l,l1 = 1 to'',i3,'' with cross terms'')') lmx34
         if (mt34.eq.2) then
         write(nlu,'(''                        U_1l exact (awr='',&
           &1p,e12.5,''):'')') awr4
         write(nlu,'(24x,''U(1, 0)='',1p,e12.5)') u1m(0)
         write(nlu,'((24x,3(:,''U(1,'',i2,'')='',1p,e12.5,2x)))')&
           (l,u1m(l),l=1,lmx34)
         else
         write(nlu,'(''                        U_1l(a(E)) exact,'',&
           &'' averaged with U_1l*a_l in each union group'')')
         endif
         if (nl34.gt.lmxp) write(nlu,'(''                        mf34'',&
           &'' orders l >'',i3,'' ignored (approximation)'')') lmxp
      else if (lfr34.eq.2) then
         write(nlu,'(''   covariance ......... warning: mf34 in cm and'',&
           &'' mf4 in lab (evaluation issue);''/&
           &''                        the mf34 (1,1) relative'',&
           &'' covariance is applied to the lab mu-bar'')')
      else
         write(nlu,'(''   covariance ......... mf34 (1,1) in lab:'',&
           &'' relative covariance applied to the lab mu-bar'')')
      endif
      write(nlu,'(''   weighting .......... a_l and mu-bar averaged'',&
        &'' with sigma(mt'',i2,'')*phi in each union group'')') mt34
      if (npend.eq.0) write(nlu,'(''                        warning:'',&
        &'' no pendf tape (npend=0): weight phi only inside the union'',&
        &'' groups (approximation)'')')
      if (ne42.gt.0) then
         write(nlu,'(''   tabulated mf4 ...... a_l and mu-bar integrated'',&
           &'' over mu: analytic for histogram and lin-lin,''/&
           &''                        gauss-legendre (20 points per'',&
           &'' panel) for log laws and for mu_lab when awr>=4'')')
         write(nlu,'(''                        max |int f dmu - 1| ='',&
           &1p,e10.3,''; renormalized above 1.e-3 at'',i5,&
           &'' energies'')') dnrm4,nnrm4
         write(nlu,'(''                        moments interpolated'',&
           &'' in energy with the mf4 tab2 law'')')
      endif
      if (ipb34.eq.0) then
         write(nlu,'(''   mean (mt'',i3,'') ....... path A: from mf4'',&
           &'' and pendf, exact cm->lab'')') mto34
      else
         write(nlu,'(''   mean (mt251) ....... path B: gendf mt251'',&
           &'' (ngout); the mf4 value is printed for comparison'')')
         ! (DLA, IAEA, 1 Dec 2026)
         if (npend.ne.0) write(nlu,'(''                        the'',&
           &'' errorr weight function (iwt) and temperature must be'',&
           &'' those of groupr'')')
      endif
      if (nout4.gt.0) write(nlu,'(''                        warning:'',&
        &i5,'' union groups outside the mf4 energy range'',&
        &'' (end values held)'')') nout4
      if (nnegm.gt.0) write(nlu,'(''                        note:'',&
        &i5,'' union groups with negative mu-bar (kept)'')') nnegm
   enddo
   return
   end subroutine msg34

   subroutine rdmf4(lmom)
   !--------------------------------------------------------------------
   ! Read mf4/mt2 and store, for each incident energy, the legendre
   ! moments a_l (l=1..lmom, frame of mf4) and the lab mu-bar
   ! (index 0) (DLA, IAEA, 30 Nov 2026).
   ! - legendre data: mu-bar(lab) = sum_m U_1m a_m, m=0..nl (cm) or
   !   a_1 (lab), with the exact U_1m (u1mex);
   ! - tabulated data: moments integrated over mu (tabmom), checked
   !   for normalization and renormalized.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   use util ! provides error
   ! externals
   integer::lmom
   ! internals
   integer::nb,nw,ltt,i,l,m,nl,np,nrf,ltot
   real(kr)::en,fn
   integer,dimension(:),allocatable::nbf,jnf
   real(kr),dimension(:),allocatable::a,xf,yf
   real(kr),dimension(:,:),allocatable::ul
   real(kr)::mom(0:lmxp),u1e(0:mxu1),labm(lmxp)
   character(60)::strng
   real(kr),parameter::tnorm=1.e-3_kr
   real(kr),parameter::zero=0

   if (allocated(eleg)) deallocate(eleg)
   if (allocated(etab)) deallocate(etab)
   if (allocated(mleg)) deallocate(mleg)
   if (allocated(mtab)) deallocate(mtab)
   ne41=0
   ne42=0
   nnrm4=0
   dnrm4=0
   iso4=0
   ! (DLA, IAEA, 1 Dec 2026) rows lmom+1..lmom+nlab34: lab moments
   ! a_l(lab), l=1..nlab34 (legord>1)
   lmom34=lmom
   ltot=lmom+nlab34
   allocate(a(2*npage+5000))
   call repoz(nendf)
   ! mt34=51: QI of the level from mf3 (DLA, IAEA, 1 Dec 2026)
   q34=0
   if (mt34.ne.2) then
      call findf(matd,3,mt34,nendf)
      call contio(nendf,0,0,a,nb,nw)
      call contio(nendf,0,0,a,nb,nw)
      q34=c2h
      call repoz(nendf)
   endif
   call findf(matd,4,mt34,nendf)
   call contio(nendf,0,0,a,nb,nw)
   awr4=c2h
   lvt4=l1h
   ltt=l2h
   if (lvt4.eq.1) then
      call listio(nendf,0,0,a,nb,nw)
      li4=l1h
      lct4=l2h
      do while (nb.ne.0)
         call moreio(nendf,0,0,a,nb,nw)
      enddo
   else
      call contio(nendf,0,0,a,nb,nw)
      li4=l1h
      lct4=l2h
   endif
   ltt4=ltt
   call u1mex(awr4,mxu1,u1m)
   if (nlab34.gt.0) allocate(ul(0:nlab34,0:mxu1))
   if (nlab34.gt.0.and.mt34.eq.2) call ulmex(awr4,nlab34,mxu1,ul)
   if (li4.eq.1.or.ltt.eq.0) then
      iso4=1
      deallocate(a)
      if (allocated(ul)) deallocate(ul)
      return
   endif

   !--legendre coefficients
   if (ltt.eq.1.or.ltt.eq.3) then
      call tab2io(nendf,0,0,a,nb,nw)
      nr41=n1h
      ne41=n2h
      if (nr41.gt.20) call error('rdmf4','too many mf4 ranges.',' ')
      do i=1,nr41
         nbt41(i)=nint(a(5+2*i))
         jnt41(i)=nint(a(6+2*i))
      enddo
      allocate(eleg(ne41))
      allocate(mleg(0:ltot,ne41))
      mleg=0
      do i=1,ne41
         call listio(nendf,0,0,a,nb,nw)
         eleg(i)=c2h
         nl=n1h
         m=1
         do while (nb.ne.0)
            m=m+nw
            call moreio(nendf,0,0,a(m),nb,nw)
         enddo
         do l=1,min(nl,lmom)
            mleg(l,i)=a(6+l)
         enddo
         if (lct4.eq.1) then
            if (nl.ge.1) mleg(0,i)=a(7)
         else if (mt34.eq.2) then
            mleg(0,i)=u1m(0)
            do m=1,min(nl,mxu1)
               mleg(0,i)=mleg(0,i)+u1m(m)*a(6+m)
            enddo
         else
            ! mt51: U_1m at this energy (DLA, IAEA, 1 Dec 2026)
            call u1mex(aeff34(eleg(i)),mxu1,u1e)
            mleg(0,i)=u1e(0)
            do m=1,min(nl,mxu1)
               mleg(0,i)=mleg(0,i)+u1e(m)*a(6+m)
            enddo
         endif
         ! lab moments l=1..nlab34 (DLA, IAEA, 1 Dec 2026)
         if (nlab34.gt.0) then
            if (lct4.eq.1) then
               do l=1,min(nl,nlab34)
                  mleg(lmom+l,i)=a(6+l)
               enddo
            else
               if (mt34.ne.2) call ulmex(aeff34(eleg(i)),nlab34,mxu1,ul)
               do l=1,nlab34
                  mleg(lmom+l,i)=ul(l,0)
                  do m=1,min(nl,mxu1)
                     mleg(lmom+l,i)=mleg(lmom+l,i)+ul(l,m)*a(6+m)
                  enddo
               enddo
            endif
         endif
      enddo
   endif

   !--tabulated distributions
   if (ltt.eq.2.or.ltt.eq.3) then
      call tab2io(nendf,0,0,a,nb,nw)
      nr42=n1h
      ne42=n2h
      if (nr42.gt.20) call error('rdmf4','too many mf4 ranges.',' ')
      do i=1,nr42
         nbt42(i)=nint(a(5+2*i))
         jnt42(i)=nint(a(6+2*i))
      enddo
      allocate(etab(ne42))
      allocate(mtab(0:ltot,ne42))
      mtab=0
      do i=1,ne42
         call rdtb1(nendf,en,nrf,nbf,jnf,np,xf,yf)
         etab(i)=en
         call tabmom(np,xf,yf,nrf,nbf,jnf,lmom,mom,fn,aeff34(en),&
           nlab34,labm)
         if (abs(fn-1).gt.dnrm4) dnrm4=abs(fn-1)
         if (abs(fn-1).gt.tnorm) nnrm4=nnrm4+1
         if (fn.gt.zero) then
            do l=0,lmom
               mtab(l,i)=mom(l)/fn
            enddo
            do l=1,nlab34
               mtab(lmom+l,i)=labm(l)/fn
            enddo
         else
            write(strng,'(''zero distribution at e='',1p,e12.5)') en
            call mess('rdmf4',strng,'moments set to zero')
         endif
      enddo
   endif
   deallocate(a)
   if (allocated(ul)) deallocate(ul)
   if (allocated(xf)) deallocate(xf)
   if (allocated(yf)) deallocate(yf)
   if (allocated(nbf)) deallocate(nbf)
   if (allocated(jnf)) deallocate(jnf)
   return
   end subroutine rdmf4

   subroutine rdtb1(nin,c2,nr,nbtx,jntx,np,x,y)
   !--------------------------------------------------------------------
   ! Read a complete tab1 record into allocatable arrays
   ! (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,nr,np
   real(kr)::c2
   integer,dimension(:),allocatable::nbtx,jntx
   real(kr),dimension(:),allocatable::x,y
   ! internals
   integer::nb,nw,i,k,ia
   real(kr),dimension(:),allocatable::a,w

   allocate(a(2*npage+5000))
   call tab1io(nin,0,0,a,nb,nw)
   c2=c2h
   nr=n1h
   np=n2h
   if (allocated(nbtx)) deallocate(nbtx)
   if (allocated(jntx)) deallocate(jntx)
   if (allocated(x)) deallocate(x)
   if (allocated(y)) deallocate(y)
   allocate(nbtx(nr),jntx(nr),x(np),y(np),w(2*np+2*npage))
   do i=1,nr
      nbtx(i)=nint(a(5+2*i))
      jntx(i)=nint(a(6+2*i))
   enddo
   ia=6+2*nr
   k=0
   do i=ia+1,nw
      k=k+1
      w(k)=a(i)
   enddo
   do while (nb.ne.0)
      call moreio(nin,0,0,a,nb,nw)
      do i=1,nw
         k=k+1
         w(k)=a(i)
      enddo
   enddo
   do i=1,np
      x(i)=w(2*i-1)
      y(i)=w(2*i)
   enddo
   deallocate(a,w)
   return
   end subroutine rdtb1

   subroutine tabmom(np,x,f,nr,nbtx,jntx,lmom,mom,fn,aa,nlb,labm)
   !--------------------------------------------------------------------
   ! Moments of a tabulated angular distribution f(mu) (frame of mf4)
   ! (DLA, IAEA, 30 Nov 2026):
   !   fn     = int f dmu                      (normalization)
   !   mom(l) = int f P_l dmu, l=1..lmom       (legendre moments)
   !   mom(0) = int f mu_lab dmu               (lab mu-bar)
   ! with mu_lab = (1+A mu)/sqrt(1+A**2+2 A mu) for cm data (lct4=2)
   ! and mu_lab = mu for lab data.  Histogram and lin-lin panels:
   ! fn and mom(1) analytic, mom(l>1) gauss-legendre (20 points (16 before lmxp=32,
   ! DLA, IAEA, 1 Dec 2026), exact
   ! for these polynomials), mom(0) analytic for A<4 and gauss-legendre
   ! for A>=4 (smooth integrand; the closed form loses precision by
   ! cancellation for large A).  Other laws: gauss-legendre for all.
   ! labm(l) = int f P_l(mu_lab) dmu, l=1..nlb (lab moments for
   ! legord>1; P_l(mu) for lab data), gauss-legendre (20 points per
   ! panel) (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::np,nr,lmom,nlb
   integer::nbtx(nr),jntx(nr)
   real(kr)::x(np),f(np),mom(0:lmom),fn,aa,labm(*)
   ! internals
   integer::k,ir,law,i,l
   real(kr)::x1,x2,p,q,xx,ww,fx,s1,s2,al,be,cc,hw,cw,xl
   real(kr)::pl(0:lmxp),pll(0:lmxp)
   real(kr),save::xg(20),wg(20)
   integer,save::init=0
   real(kr),parameter::zero=0

   if (init.eq.0) then
      call gauleg(20,xg,wg)
      init=1
   endif
   ! aa: cm->lab mass ratio (awr for the elastic, aeff34(e) for mt51)
   ! (argument added, DLA, IAEA, 1 Dec 2026)
   mom=0
   fn=0
   do l=1,nlb
      labm(l)=0
   enddo
   ir=1
   do k=1,np-1
      do while (ir.lt.nr.and.k+1.gt.nbtx(ir))
         ir=ir+1
      enddo
      law=jntx(ir)
      x1=x(k)
      x2=x(k+1)
      if (x2.le.x1) cycle
      hw=(x2-x1)/2
      cw=(x2+x1)/2
      ! lab moments (DLA, IAEA, 1 Dec 2026)
      if (nlb.gt.0) then
         do i=1,20
            xx=cw+hw*xg(i)
            ww=hw*wg(i)
            if (law.eq.1) then
               fx=f(k)
            else
               call terp1(x1,f(k),x2,f(k+1),xx,fx,law)
            endif
            xl=xx
            if (lct4.ne.1) xl=(1+aa*xx)/sqrt(1+aa**2+2*aa*xx)
            call legpol(xl,nlb,pll)
            do l=1,nlb
               labm(l)=labm(l)+ww*fx*pll(l)
            enddo
         enddo
      endif
      if (law.eq.1.or.law.eq.2) then
         if (law.eq.1) then
            q=0
            p=f(k)
         else
            q=(f(k+1)-f(k))/(x2-x1)
            p=f(k)-q*x1
         endif
         fn=fn+p*(x2-x1)+q*(x2**2-x1**2)/2
         mom(1)=mom(1)+p*(x2**2-x1**2)/2+q*(x2**3-x1**3)/3
         if (lmom.ge.2.or.(lct4.ne.1.and.aa.ge.4)) then
            do i=1,20
               xx=cw+hw*xg(i)
               ww=hw*wg(i)
               fx=p+q*xx
               if (lmom.ge.2) then
                  call legpol(xx,lmom,pl)
                  do l=2,lmom
                     mom(l)=mom(l)+ww*fx*pl(l)
                  enddo
               endif
               if (lct4.ne.1.and.aa.ge.4) mom(0)=mom(0)+&
                 ww*fx*(1+aa*xx)/sqrt(1+aa**2+2*aa*xx)
            enddo
         endif
         if (lct4.ne.1.and.aa.lt.4) then
            ! s=1+A**2+2*A*mu, f=al+be*s, mu_lab=(s+1-A**2)/(2*sqrt(s))
            be=q/(2*aa)
            al=p-q*(1+aa**2)/(2*aa)
            cc=1-aa**2
            s1=1+aa**2+2*aa*x1
            s2=1+aa**2+2*aa*x2
            mom(0)=mom(0)+(fsa(s2)-fsa(s1))/(4*aa)
         endif
      else
         do i=1,20
            xx=cw+hw*xg(i)
            ww=hw*wg(i)
            call terp1(x1,f(k),x2,f(k+1),xx,fx,law)
            fn=fn+ww*fx
            call legpol(xx,lmom,pl)
            do l=1,lmom
               mom(l)=mom(l)+ww*fx*pl(l)
            enddo
            if (lct4.ne.1) mom(0)=mom(0)+&
              ww*fx*(1+aa*xx)/sqrt(1+aa**2+2*aa*xx)
         enddo
      endif
   enddo
   if (lct4.eq.1) mom(0)=mom(1)
   return

   contains

   real(kr) function fsa(s)
   real(kr)::s
   fsa=2*al*cc*sqrt(s)+2*(al+be*cc)*s*sqrt(s)/3+2*be*s*s*sqrt(s)/5
   end function fsa

   end subroutine tabmom

   subroutine legpol(x,n,p)
   !--------------------------------------------------------------------
   ! Legendre polynomials P_0..P_n at x (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::x,p(0:n)
   ! internals
   integer::l

   p(0)=1
   if (n.ge.1) p(1)=x
   do l=2,n
      p(l)=((2*l-1)*x*p(l-1)-(l-1)*p(l-2))/l
   enddo
   return
   end subroutine legpol

   subroutine gauleg(n,x,w)
   !--------------------------------------------------------------------
   ! Gauss-Legendre nodes and weights on [-1,1]
   ! (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   integer::n
   real(kr)::x(n),w(n)
   ! internals
   integer::i,j,m,it
   real(kr)::z,z1,p1,p2,p3,pp

   m=(n+1)/2
   do i=1,m
      z=cos(pi*(i-0.25e0_kr)/(n+0.5e0_kr))
      do it=1,100
         p1=1
         p2=0
         do j=1,n
            p3=p2
            p2=p1
            p1=((2*j-1)*z*p2-(j-1)*p3)/j
         enddo
         pp=n*(z*p1-p2)/(z*z-1)
         z1=z
         z=z1-p1/pp
         if (abs(z-z1).le.1.e-15_kr) exit
      enddo
      x(i)=-z
      x(n+1-i)=z
      w(i)=2/((1-z*z)*pp*pp)
      w(n+1-i)=w(i)
   enddo
   return
   end subroutine gauleg

   subroutine u1mex(a,mmax,u)
   !--------------------------------------------------------------------
   ! Exact elastic cm->lab coefficients for the lab mu-bar
   !   U_1m = (2m+1)/2 int mu_lab(mu) P_m(mu) dmu, m=0..mmax,
   !   mu_lab = (1+a mu)/sqrt(1+a**2+2 a mu),
   ! so that mu-bar(lab) = sum_m U_1m a_m(cm) with a_0=1.  The variable
   ! mu=-1+2t**2 removes the square-root behaviour at mu=-1 for a~1;
   ! composite gauss-legendre, 64 panels x 16 points in t
   ! (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::mmax
   real(kr)::a,u(0:mmax)
   ! internals
   integer::ip,i,m
   integer,parameter::npan=64
   real(kr)::xg(16),wg(16),t,wt,x,ml
   real(kr),dimension(:),allocatable::p

   allocate(p(0:mmax))
   call gauleg(16,xg,wg)
   u=0
   do ip=1,npan
      do i=1,16
         t=(ip-1+(1+xg(i))/2)/npan
         wt=wg(i)/(2*npan)
         x=-1+2*t*t
         ml=(1+a*x)/sqrt(1+a*a+2*a*x)
         call legpol(x,mmax,p)
         do m=0,mmax
            u(m)=u(m)+wt*4*t*ml*p(m)
         enddo
      enddo
   enddo
   do m=0,mmax
      u(m)=u(m)*(2*m+1)/2
   enddo
   deallocate(p)
   return
   end subroutine u1mex

   subroutine ulmex(a,lmax,kmax,u)
   !--------------------------------------------------------------------
   ! Exact two-body cm->lab coefficients of the lab legendre moments
   !   U_lk = (2k+1)/2 int P_l(mu_lab(mu)) P_k(mu) dmu,
   !   l=0..lmax, k=0..kmax, mu_lab = (1+a mu)/sqrt(1+a**2+2 a mu),
   ! so that a_l(lab) = sum_k U_lk a_k(cm) with a_0=1 (the row l=1 is
   ! u1mex).  Same quadrature as u1mex (mu=-1+2t**2, 64 panels x 16
   ! points in t) (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::lmax,kmax
   real(kr)::a,u(0:lmax,0:kmax)
   ! internals
   integer::ip,i,l,k
   integer,parameter::npan=64
   real(kr)::xg(16),wg(16),t,wt,x,ml
   real(kr),dimension(:),allocatable::p,pl

   allocate(p(0:kmax),pl(0:lmax))
   call gauleg(16,xg,wg)
   u=0
   do ip=1,npan
      do i=1,16
         t=(ip-1+(1+xg(i))/2)/npan
         wt=wg(i)/(2*npan)
         x=-1+2*t*t
         ml=(1+a*x)/sqrt(1+a*a+2*a*x)
         call legpol(x,kmax,p)
         call legpol(ml,lmax,pl)
         do k=0,kmax
            do l=0,lmax
               u(l,k)=u(l,k)+wt*4*t*pl(l)*p(k)
            enddo
         enddo
      enddo
   enddo
   do k=0,kmax
      do l=0,lmax
         u(l,k)=u(l,k)*(2*k+1)/2
      enddo
   enddo
   deallocate(p,pl)
   return
   end subroutine ulmex

   real(kr) function aeff34(e)
   !--------------------------------------------------------------------
   ! cm->lab mass ratio of the mf34 reaction mt34 at incident energy e
   ! (DLA, IAEA, 1 Dec 2026): awr for the elastic (mt34=2); for a
   ! discrete level (mt34=51, q34=QI<0) the two-body value
   !   a(e) = awr*sqrt(1+(awr+1)*q34/(awr*e)),
   ! zero below the threshold (mu_lab = mu_cm transformation then
   ! gives the cm velocity only; these energies have zero weight).
   !--------------------------------------------------------------------
   real(kr)::e
   real(kr)::t
   if (mt34.eq.2.or.q34.eq.0.or.e.le.0) then
      aeff34=awr4
   else
      t=1+(awr4+1)*q34/(awr4*e)
      if (t.lt.0) t=0
      aeff34=awr4*sqrt(t)
   endif
   return
   end function aeff34

   subroutine angmom(e,lmom,mom)
   !--------------------------------------------------------------------
   ! Moments a_l (l=1..lmom) and lab mu-bar (index 0) of the mf4/mt2
   ! distribution at energy e, interpolated with the mf4 tab2 law
   ! (DLA, IAEA, 30 Nov 2026).  Outside the mf4 range the end values
   ! are held.  legord>1: mom(lmom+l), l=1..nlab34, lab moments
   ! (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::lmom
   real(kr)::e,mom(0:lmom+nlab34)
   ! internals
   integer::l
   real(kr)::u0(0:0)
   real(kr),dimension(:,:),allocatable::ul
   real(kr),parameter::zero=0

   mom=0
   if (iso4.eq.1) then
      if (lct4.ne.1) then
         if (mt34.eq.2) then
            mom(0)=u1m(0)
         else
            ! mt51: U_10 at e (DLA, IAEA, 1 Dec 2026)
            call u1mex(aeff34(e),0,u0)
            mom(0)=u0(0)
         endif
         if (nlab34.gt.0) then
            allocate(ul(0:nlab34,0:0))
            call ulmex(aeff34(e),nlab34,0,ul)
            do l=1,nlab34
               mom(lmom+l)=ul(l,0)
            enddo
            deallocate(ul)
         endif
      endif
      return
   endif
   if (ne41.gt.0.and.(ne42.eq.0.or.e.lt.eleg(ne41))) then
      call tbintp(e,ne41,eleg,mleg,lmom+nlab34,nr41,nbt41,jnt41,mom)
   else
      call tbintp(e,ne42,etab,mtab,lmom+nlab34,nr42,nbt42,jnt42,mom)
   endif
   return
   end subroutine angmom

   subroutine tbintp(e,n,ex,my,lmom,nr,nbtx,jntx,y)
   !--------------------------------------------------------------------
   ! Interpolate the moment table my(0:lmom,n) at e
   ! (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::n,lmom,nr,nbtx(*),jntx(*)
   real(kr)::e,ex(n),my(0:lmom,n),y(0:lmom)
   ! internals
   integer::lo,hi,mid,ir,law,lw,l
   real(kr),parameter::zero=0

   if (e.le.ex(1)) then
      y=my(:,1)
      return
   endif
   if (e.ge.ex(n)) then
      y=my(:,n)
      return
   endif
   ! largest lo with ex(lo).le.e
   lo=1
   hi=n
   do while (hi-lo.gt.1)
      mid=(lo+hi)/2
      if (ex(mid).le.e) then
         lo=mid
      else
         hi=mid
      endif
   enddo
   ir=1
   do while (ir.lt.nr.and.lo+1.gt.nbtx(ir))
      ir=ir+1
   enddo
   law=jntx(ir)
   do l=0,lmom
      lw=law
      if ((lw.eq.4.or.lw.eq.5).and.my(l,lo)*my(l,lo+1).le.zero) lw=lw-2
      call terp1(ex(lo),my(l,lo),ex(lo+1),my(l,lo+1),e,y(l),lw)
   enddo
   return
   end subroutine tbintp

   real(kr) function angnxt(e)
   !--------------------------------------------------------------------
   ! Next mf4 incident energy above e (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   ! externals
   real(kr)::e
   ! internals
   real(kr),parameter::big=1.e30_kr
   real(kr),parameter::up=1.000000001e0_kr

   angnxt=big
   if (ne41.gt.0) angnxt=min(angnxt,nxt1(ne41,eleg))
   if (ne42.gt.0) angnxt=min(angnxt,nxt1(ne42,etab))
   return

   contains

   real(kr) function nxt1(n,ex)
   ! smallest ex(i) > e*up (binary search)
   integer::n
   real(kr)::ex(n)
   integer::lo,hi,mid
   nxt1=big
   if (ex(n).le.e*up) return
   if (ex(1).gt.e*up) then
      nxt1=ex(1)
      return
   endif
   lo=1
   hi=n
   do while (hi-lo.gt.1)
      mid=(lo+hi)/2
      if (ex(mid).le.e*up) then
         lo=mid
      else
         hi=mid
      endif
   enddo
   nxt1=ex(hi)
   end function nxt1

   end function angnxt

   subroutine mubgrp(lmom,bm,wj)
   !--------------------------------------------------------------------
   ! Average the mf4 moments over the union groups with the weight
   ! sigma_el(E)*phi(E) (DLA, IAEA, 30 Nov 2026):
   !   wj(j)   = int_j sigma_el phi dE
   !   bm(l,j) = int_j sigma_el phi a_l dE / wj(j), l=1..lmom
   !   bm(0,j) = int_j sigma_el phi mu-bar(lab) dE / wj(j)
   ! Panels between the pendf points, the mf4 energies and the steps
   ! of the weight function (egtwtf), 4-point gauss-legendre in each.
   ! sigma_el from the pendf tape (npend) at tempin; with npend=0 the
   ! weight is phi only.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   use util ! provides error
   ! externals
   integer::lmom
   real(kr)::bm(0:lmom+nlab34,nunion),wj(nunion)
   ! internals
   integer::nb,nw,idone,j,k,ks,ir,law,nes,nrs,idis,ip,lt,l,kk
   real(kr)::e,en,ef,ulo,uhi,x,wk,s,phi,w,wtf,wf34
   real(kr)::xg(4),wg(4),mom(0:2*lmxp),acc(0:2*lmxp)
   real(kr)::cacc(lmxp),ue(0:lmxp)
   real(kr),dimension(:,:),allocatable::ulp,cacl
   logical::lcb
   integer,dimension(:),allocatable::nbs,jns
   real(kr),dimension(:),allocatable::es,ss,scr
   character(60)::strng
   real(kr),parameter::up=1.000000001e0_kr
   real(kr),parameter::zero=0

   call gauleg(4,xg,wg)
   nout4=0
   if (allocated(fu34)) deallocate(fu34)
   allocate(fu34(nunion))
   ! mt51 with mf34 and mf4 in cm: c_l = <U_1l(a(E)) a_l>, with the
   ! energy-dependent two-body U of the level (DLA, IAEA, 1 Dec 2026)
   lcb=(mt34.ne.2.and.lfr34.eq.2.and.lct4.ne.1)
   if (allocated(cbm)) deallocate(cbm)
   allocate(cbm(lmx34,nunion))
   cbm=0
   ! legord>1 (DLA, IAEA, 1 Dec 2026): lab moments in bm(lmom+l), and
   ! for mt51 in cm c(l,k) = <U_lk(a(E)) a_k>, l=2..nlab34, in
   ! clab34(l,k,j), with U_lk at the middle of each integration panel
   lt=lmom+nlab34
   if (lcb.and.nlab34.gt.0) then
      if (allocated(clab34)) deallocate(clab34)
      allocate(clab34(nlab34,max(lmx34,nlab34),nunion))
      clab34=0
      allocate(ulp(0:nlab34,0:lmx34),cacl(nlab34,lmx34))
   endif

   !--elastic cross section at tempin from the pendf tape
   nes=0
   if (npend.ne.0) then
      allocate(scr(npage+50))
      call repoz(npend)
      call findf(matd,1,0,npend)
      call contio(npend,0,0,scr,nb,nw)
      idone=0
      do while (idone.eq.0)
         if (iverf.ge.5) call contio(npend,0,0,scr,nb,nw)
         if (iverf.ge.6) call contio(npend,0,0,scr,nb,nw)
         call hdatio(npend,0,0,scr,nb,nw)
         if (abs(c1h-tempin).le.tempin/10000) idone=1
         if (idone.eq.0) then
            if (c1h.gt.tempin) idone=2
            if (idone.eq.0) then
               call tomend(npend,0,0,scr)
               call contio(npend,0,0,scr,nb,nw)
               if (math.ne.matd) idone=2
            endif
         endif
      enddo
      if (idone.eq.2) then
         write(strng,'(''unable to find temp='',1p,e11.3)') tempin
         call error('mubgrp',strng,' ')
      endif
      ! sigma of mt34 (DLA, IAEA, 1 Dec 2026)
      call findf(matd,3,mt34,npend)
      call contio(npend,0,0,scr,nb,nw)
      call rdtb1(npend,x,nrs,nbs,jns,nes,es,ss)
      deallocate(scr)
   endif

   !--weight function
   call egtwtf(zero,ef,idis,0,wtf)

   !--loop over union groups
   ks=1
   ip=1
   ir=1
   do j=1,nunion
      ulo=un(j)
      uhi=un(j+1)
      if (iso4.eq.0) then
         if (ne41.gt.0.and.ne42.eq.0) then
            if (ulo.lt.eleg(1)*(2-up).or.uhi.gt.eleg(ne41)*up)&
              nout4=nout4+1
         else if (ne42.gt.0.and.ne41.eq.0) then
            if (ulo.lt.etab(1)*(2-up).or.uhi.gt.etab(ne42)*up)&
              nout4=nout4+1
         else if (ne42.gt.0) then
            if (ulo.lt.eleg(1)*(2-up).or.uhi.gt.etab(ne42)*up)&
              nout4=nout4+1
         endif
      endif
      w=0
      wf34=0
      acc=0
      cacc=0
      if (allocated(cacl)) cacl=0
      e=ulo
      do while (e.lt.uhi/up)
         en=uhi
         if (nes.gt.0) then
            do while (ks.le.nes)
               if (es(ks).gt.e*up) exit
               ks=ks+1
            enddo
            if (ks.le.nes) en=min(en,es(ks))
         endif
         if (iso4.eq.0) en=min(en,angnxt(e))
         call egtwtf(e,ef,idis,0,wtf)
         if (ef.gt.e*up) en=min(en,ef)
         if (allocated(cacl)) call ulmex(aeff34((e+en)/2),nlab34,lmx34,ulp)
         do k=1,4
            x=e+(en-e)*(1+xg(k))/2
            wk=wg(k)*(en-e)/2
            if (nes.gt.0) then
               s=0
               if (x.ge.es(1).and.x.le.es(nes)) then
                  ! x increases monotonically: forward pointers
                  do while (ip.lt.nes-1)
                     if (es(ip+1).gt.x) exit
                     ip=ip+1
                  enddo
                  do while (ir.lt.nrs)
                     if (ip+1.le.nbs(ir)) exit
                     ir=ir+1
                  enddo
                  law=jns(ir)
                  call terp1(es(ip),ss(ip),es(ip+1),ss(ip+1),x,s,law)
               endif
            else
               s=1
            endif
            call egtwtf(x,ef,idis,0,phi)
            call angmom(x,lmom,mom)
            w=w+wk*s*phi
            wf34=wf34+wk*phi
            acc(0:lt)=acc(0:lt)+wk*s*phi*mom(0:lt)
            if (lcb.and.s.ne.zero) then
               call u1mex(aeff34(x),lmx34,ue)
               cacc(1:lmx34)=cacc(1:lmx34)+&
                 wk*s*phi*ue(1:lmx34)*mom(1:lmx34)
               if (allocated(cacl)) then
                  do kk=1,lmx34
                     do l=2,nlab34
                        cacl(l,kk)=cacl(l,kk)+wk*s*phi*ulp(l,kk)*mom(kk)
                     enddo
                  enddo
               endif
            endif
         enddo
         e=en
      enddo
      wj(j)=w
      fu34(j)=wf34
      if (w.gt.zero) then
         bm(0:lt,j)=acc(0:lt)/w
         if (lcb) cbm(1:lmx34,j)=cacc(1:lmx34)/w
         if (allocated(cacl)) clab34(2:nlab34,1:lmx34,j)=&
           cacl(2:nlab34,1:lmx34)/w
      else
         call angmom(sqrt(ulo*uhi),lmom,mom)
         bm(0:lt,j)=mom(0:lt)
      endif
   enddo
   if (allocated(ulp)) deallocate(ulp)
   if (allocated(cacl)) deallocate(cacl)
   if (allocated(es)) deallocate(es)
   if (allocated(ss)) deallocate(ss)
   if (allocated(nbs)) deallocate(nbs)
   if (allocated(jns)) deallocate(jns)
   return
   end subroutine mubgrp

   subroutine alsigc(ncg,ncm,nun,alsig,clflx,b,egt,flux,sig,alp,ld,ld1,mt1,mt2)
   !--------------------------------------------------------------------
   ! Calculate the coarse group legendre*sigma
   !--------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   integer::ncg,ncm,nun,ld,ld1,mt1,mt2
   real(kr)::alsig(ncg,2),clflx(ncg,2),b(*),egt(nun+1),flux(nun),&
      sig(nun+1),alp(nun)
   ! internals
   integer::i,ig,jg,izero
   integer::mfinit=0
   real(kr)::wg

   !--initialize
   izero=0
   if (nlump.gt.0) call error('alsigc','no coded lump xsec.',' ')
   if (mfinit.eq.0) then
      mfinit=3
      do i=1,nunion+1
         egt(i)=sigfig(egt(i),ndig,0)
      enddo
      do i=1,ngn+1
         egn(i)=sigfig(egn(i),ndig,0)
      enddo
   endif

   !--compute cross-group legendre*sigma*flux and sigma*flux
   call rdsig(matd,mt1,izero,izero,b,sig)
   call rdlgnd(nscr4,matd,mt1,ld,b,alp)
   do ig=1,ngn
      alsig(ig,1)=0
      clflx(ig,1)=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         ! (DLA, IAEA, 30 Nov 2026) weight int sigma_el*phi
         if (npend.ne.0) then
            wg=wunion(jg)
         else
            wg=sig(jg)*flux(jg)
         endif
         alsig(ig,1)=alsig(ig,1)+alp(jg)*wg
         clflx(ig,1)=clflx(ig,1)+wg
      enddo
      ! (DLA, IAEA, 1 Dec 2026) groups below the threshold (mt51)
      if (clflx(ig,1).ne.0) alsig(ig,1)=alsig(ig,1)/clflx(ig,1)
   enddo
   call rdsig(matd,mt2,izero,izero,b,sig)
   call rdlgnd(nscr4,matd,mt2,ld1,b,alp)
   do ig=1,ngn
      alsig(ig,2)=0
      clflx(ig,2)=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         ! (DLA, IAEA, 30 Nov 2026) weight int sigma_el*phi
         if (npend.ne.0) then
            wg=wunion(jg)
         else
            wg=sig(jg)*flux(jg)
         endif
         alsig(ig,2)=alsig(ig,2)+alp(jg)*wg
         clflx(ig,2)=clflx(ig,2)+wg
      enddo
      if (clflx(ig,2).ne.0) alsig(ig,2)=alsig(ig,2)/clflx(ig,2)
   enddo

   return
   end subroutine alsigc

   subroutine musigc(ncg,ncm,nun,csig,cflx,b,egt,flux,sig,alp)
   !--------------------------------------------------------------------
   ! Calculate the coarse group mubar
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   use util ! provides sigfig
   ! externals
   integer::ncg,ncm,nun
   real(kr)::csig(ncg,ncm),cflx(ncg),b(*),egt(nun+1)
   real(kr)::flux(nun),sig(nun+1),alp(nun)
   ! internal
   integer::i,mt,nun1,ig,jg,ibase,ip,nb,nw,ngn1,ix,loc,np,nwds
   integer::ngnp1,izero,l,l0
   real(kr)::abit,wg
   real(kr)::c(6)
   real(kr),dimension(:),allocatable::cmuf
   real(kr),parameter::zero=0
   character(2)::hmt='mt'
   character(5)::uline='-----'

   izero=0
   !--put the coarse group structure on nout, ala groupr
   if (nout.ne.0) then
      math=matd
      mfh=1
      mth=451
      b(1)=za
      b(2)=awr
      ! pass iverf on to covr
      b(3)=iverf
      ! modified (DLA, IAEA)
      b(4)=irelco
      b(5)=-11
      b(6)=0
      call contio(0,nout,0,b,nb,nw)
      b(1)=tempin
      b(2)=0
      b(3)=ngn
      b(4)=0
      nw=6
      ngnp1=ngn+1
      do i=1,ngnp1
         nw=nw+1
         b(nw)=egn(i)
      enddo
      np=nw-6
      b(5)=np
      loc=1
      call listio(0,nout,0,b(loc),nb,nw)
      do while (nb.gt.0)
        loc=loc+nw
        call moreio(0,nout,0,b(loc),nb,nw)
      enddo
     call asend(nout,0)
     call afend(nout,0)
   endif

   !--initialize
   mfd=3
   nun1=nunion+1
   do i=1,nun1
      egt(i)=sigfig(egt(i),ndig,0)
   enddo
   ngn1=ngn+1
   do i=1,ngn1
      egn(i)=sigfig(egn(i),ndig,0)
   enddo

   !--calculate coarse group flux
   do ig=1,ngn
      cflx(ig)=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         cflx(ig)=cflx(ig)+flux(jg)
      enddo
   enddo

   !--mt=251, mubar: average cosine of the scattering angle
   !--(laboratory system) for elastic scattering.
   !--compute cross-group cross sections and write on output tape.
   math=matd
   mfh=3
   mth=mt34
   call rdsig(math,mth,izero,izero,b,sig)
   ! mt34 (2 or 51) and output mto34 (251 or 254) (DLA, IAEA, 1 Dec 2026)
   ! modified (DLA, IAEA, 30 Nov 2026): the union-group lab mu-bar
   ! (amul) comes from grpav4: exact cm->lab from mf4 (no U applied
   ! to lab data, no stale U from an earlier errorr run) or the gendf
   ! mt251.  amulf is the mf4 value, printed for comparison with a
   ! gendf tape.
   ix=1
   allocate(cmuf(ngn))
   do ig=1,ngn
      csig(ig,ix)=0
      cmuf(ig)=0
      abit=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         if (npend.ne.0) then
            wg=wunion(jg)
         else
            wg=sig(jg)*flux(jg)
         endif
         csig(ig,ix)=csig(ig,ix)+wg*amul(jg)
         cmuf(ig)=cmuf(ig)+wg*amulf(jg)
         abit=abit+wg
      enddo
      if (abit.ne.zero) then
         csig(ig,ix)=csig(ig,ix)/abit
         cmuf(ig)=cmuf(ig)/abit
      endif
   enddo

   mfh=3
   mth=mto34
   if (nout.eq.0) go to 320
   b(1)=za
   b(2)=0
   b(3)=0
   b(4)=0
   b(5)=ngn
   b(6)=0
   ibase=6
   ip=0
   do 310 ig=1,ngn
      ip=ip+1
      b(ibase+ip)=csig(ig,ix)
      if (ip.lt.npage.and.ig.lt.ngn) go to 310
      if (ibase.eq.0) go to 300
      call listio(0,nout,0,b,nb,nwds)
      ibase=0
      ip=0
      go to 310
  300 call moreio(0,nout,0,b,nb,ip)
      ip=0
  310 continue
      call asend(nout,0)
  320 continue

   !--legord>1: group lab moments a_l, l=1..nlab34 (l=1: the mt251
   !--mean above; l>=2 from mf4, same weights), written as mf3/mtl34,
   !--one list record per order (DLA, IAEA, 1 Dec 2026)
   if (nlab34.gt.0) then
      if (allocated(amg34)) deallocate(amg34)
      allocate(amg34(nlab34,ngn))
      if (allocated(w34)) deallocate(w34)
      allocate(w34(nunion))
      do jg=1,nunion
         if (npend.ne.0) then
            w34(jg)=wunion(jg)
         else
            w34(jg)=sig(jg)*flux(jg)
         endif
      enddo
      do ig=1,ngn
         amg34(1,ig)=csig(ig,ix)
         do l=2,nlab34
            amg34(l,ig)=0
         enddo
         abit=0
         do jg=1,nunion
            if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
            do l=2,nlab34
               amg34(l,ig)=amg34(l,ig)+w34(jg)*mlab34(l,jg)
            enddo
            abit=abit+w34(jg)
         enddo
         if (abit.ne.zero) then
            do l=2,nlab34
               amg34(l,ig)=amg34(l,ig)/abit
            enddo
         endif
      enddo
      if (nout.ne.0) then
         mfh=3
         mth=mtl34
         ! il0=2: also l=0 (a_0=1, the relative magnitude), as mt295
         ! (DLA, IAEA, 3 Dec 2026)
         l0=1
         if (il0.eq.2) l0=0
         do l=l0,nlab34
            b(1)=za
            b(2)=0
            b(3)=l
            b(4)=nlab34
            b(5)=ngn
            b(6)=0
            do ig=1,ngn
               if (l.eq.0) then
                  b(6+ig)=1
               else
                  b(6+ig)=amg34(l,ig)
               endif
            enddo
            nw=6+ngn
            loc=1
            call listio(0,nout,0,b(loc),nb,nw)
            do while (nb.ne.0)
               loc=loc+nw
               call moreio(0,nout,0,b(loc),nb,nw)
            enddo
         enddo
         call asend(nout,0)
      endif
      write(nsyso,'(/'' mt'',i3,'': lab legendre moments a_l of mt'',&
        &i2,'' (l=1: mt'',i3,''; l>=2: mf4, sigma*phi weighted)''/&
        &'' group   lower energy  a_1 ... a_l'')') mtl34,mt34,mto34
      do ig=1,ngn
         write(nsyso,'(i5,1p,e14.5,(t21,6e12.4))') ig,egn(ig),&
           (amg34(l,ig),l=1,nlab34)
      enddo
      !--il0=2 (DLA, IAEA, 3 Dec 2026): sigma*a_l, l=0..nlab34, the
      !--legendre components of the differential cross section (barn),
      !--sigma_G a_l(G) = sum_u w34(u) b_l(u) / phi_G, written as
      !--mf3/mts34, one list record per order (l=0: sigma)
      if (il0.eq.2) then
         if (allocated(sg34)) deallocate(sg34)
         allocate(sg34(0:nlab34,ngn))
         do ig=1,ngn
            abit=0
            wg=0
            do jg=1,nunion
               if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
               abit=abit+w34(jg)
               if (npend.ne.0) then
                  wg=wg+fu34(jg)
               else
                  wg=wg+flux(jg)
               endif
            enddo
            sg34(0,ig)=0
            if (wg.gt.zero) sg34(0,ig)=abit/wg
            do l=1,nlab34
               sg34(l,ig)=sg34(0,ig)*amg34(l,ig)
            enddo
         enddo
         if (nout.ne.0) then
            mfh=3
            mth=mts34
            do l=0,nlab34
               b(1)=za
               b(2)=0
               b(3)=l
               b(4)=nlab34
               b(5)=ngn
               b(6)=0
               do ig=1,ngn
                  b(6+ig)=sg34(l,ig)
               enddo
               nw=6+ngn
               loc=1
               call listio(0,nout,0,b(loc),nb,nw)
               do while (nb.ne.0)
                  loc=loc+nw
                  call moreio(0,nout,0,b(loc),nb,nw)
               enddo
            enddo
            call asend(nout,0)
         endif
         write(nsyso,'(/'' mt'',i3,'': sigma*a_l of mt'',i2,&
           &'' (barn), l=0 (sigma) to'',i3/&
           &'' group   lower energy  sigma*a_0 ... sigma*a_l'')')&
           mts34,mt34,nlab34
         do ig=1,ngn
            write(nsyso,'(i5,1p,e14.5,(t21,6e12.4))') ig,egn(ig),&
              (sg34(l,ig),l=0,nlab34)
         enddo
      endif
   endif

   !--print cross sections in columns.
   mt=mto34
   write(nsyso,'(/,'' table of multigroup data'',//,&
     &'' group   lower       group     cosine'',/,&
     &''  no.    energy      flux  '',4x,4(a2,i3,7x))') hmt,mt
   write(nsyso,'('' -----   ------      ----- '',4x,4(2a5,2x))') (uline,i=1,2)
   if (ipb34.eq.0) then
      do ig=1,ngn
         c(1)=csig(ig,1)
         write(nsyso,'(i5,1p,6e12.4)') ig,egn(ig),cflx(ig),c(1)
      enddo
   else
      ! (DLA, IAEA, 30 Nov 2026): gendf mu-bar and mf4 calculation
      write(nsyso,'(/'' mt251 from the gendf tape; columns 5-6: mf4'',&
        &'' calculation (sigma_el*phi weighted) and difference'')')
      do ig=1,ngn
         c(1)=csig(ig,1)
         write(nsyso,'(i5,1p,6e12.4)') ig,egn(ig),cflx(ig),c(1),&
           cmuf(ig),cmuf(ig)-c(1)
      enddo
   endif
   deallocate(cmuf)
   if (nout.ne.0) call afend(nout,0)
   return

   end subroutine musigc

   subroutine rdlgnd(nscr4,matd,mtd,npl,b,alp)
   !--------------------------------------------------------------------
   ! read legendre coefficient from nscr4 tape produced by
   ! subroutine grpav4.
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provdes repoz
   ! externals
   integer::nscr4,matd,mtd,npl
   real(kr)::b(*),alp(*)
   ! internals
   integer::nl,ngt,i,il,jg,nb,nwds

   !--set up header record
   call repoz(nscr4)
   call findf(matd,4,mtd,nscr4)
   call contio(nscr4,0,0,b,nb,nwds)
   nl=l2h
   ngt=n2h
   do i=1,ngt
      alp(i)=0
   enddo
   if (npl.gt.nl) return
   il=npl+7

   !--retrieve desired legendre coefficient
   jg=0
   do while (jg.lt.ngt)
      call listio(nscr4,0,0,b,nb,nwds)
      jg=n2h
      alp(jg)=b(il)
   enddo
   return
   end subroutine rdlgnd

   subroutine fssigc(ncg,ncm,nun,csig,cflx,b,egt,flux,sig)
   !--------------------------------------------------------------------
   ! Calculate the coarse group fission spectrum chi.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   use util ! provides sigfig
   ! externals
   integer::ncg,ncm,nun
   real(kr)::csig(ncg,ncm),cflx(ncg),b(*),egt(nun+1),flux(nun),sig(nun+1)
   ! internals
   integer::nb,nw,nwds,ngnp1,i,np,loc,ig,jg,ibase,mt,nun1,ngn1,ix,ip
   real(kr)::c(6)
   real(kr),dimension(:),allocatable::chig,chie
   character(2)::hmt='mt'
   character(5)::uline='-----'

   !--put the coarse group structure on nout, ala groupr
   if (nout.ne.0) then
      math=matd
      mfh=1
      mth=451
      b(1)=za
      b(2)=awr
      b(3)=iverf
      ! modified (DLA, IAEA)
      b(4)=irelco
      b(5)=-12
      b(6)=0
      call contio(0,nout,0,b,nb,nw)
      b(1)=tempin
      b(2)=0
      b(3)=ngn
      b(4)=0
      nw=6
      ngnp1=ngn+1
      do i=1,ngnp1
         nw=nw+1
         b(nw)=egn(i)
      enddo
      np=nw-6
      b(5)=np
      loc=1
      call listio(0,nout,0,b(loc),nb,nw)
      do while (nb.gt.0)
         loc=loc+nw
         call moreio(0,nout,0,b(loc),nb,nw)
      enddo
      call asend(nout,0)
      call afend(nout,0)
   endif

   !--initialize
   nun1=nunion+1
   do i=1,nun1
      egt(i)=sigfig(egt(i),ndig,0)
   enddo
   ngn1=ngn+1
   do i=1,ngn1
      egn(i)=sigfig(egn(i),ndig,0)
   enddo

   !--calculate coarse group flux
   do ig=1,ngn
      cflx(ig)=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         cflx(ig)=cflx(ig)+flux(jg)
      enddo
   enddo

   !--mt=18, chi: fission spectrum (mf=5/mt=18)
   !--compute cross-group cross sections and write on output tape.
   math=matd
   mfh=5
   mth=18
   call rdchi(math,b,sig)
   ix=1
   ! modified (DLA, IAEA, 7 Dec 2026): the union-group chi of colaps is
   ! the probability of the union group, so the chi of a user group is
   ! the sum over its union groups (it was their flux-weighted average)
   do ig=1,ngn
      csig(ig,ix)=0
      do jg=1,nunion
         if (egt(jg).lt.egn(ig).or.egt(jg).ge.egn(ig+1)) cycle
         csig(ig,ix)=csig(ig,ix)+sig(jg)
      enddo
   enddo
   ! modified (DLA, IAEA, 1 Dec 2026): the gendf chi corresponds to
   ! the mf35 subsection only for a groupr mf6/mt18 matrix with efmean
   ! given (igflag=1: average over the incident group of efmean).  With
   ! groupr mfd=5 (spectrum at the lowest incident energy) or with
   ! ifissp>0 (colaps gives the same lowest-energy spectrum) it gave
   ! wrong relative covariances for the subsections at higher incident
   ! energies; in these cases chi is the endf spectrum (mf5, or mf6)
   ! at efmean, the one used for the zero-sum test.  Both are printed.
   allocate(chig(ngn),chie(ngn))
   do ig=1,ngn
      chig(ig)=csig(ig,ix)
   enddo
   call spcint(mts(1),efmean,ngn,egn,chie)
   if (mffis.ne.6.or.igflag.eq.0) then
      do ig=1,ngn
         csig(ig,ix)=chie(ig)
      enddo
   endif
   if (nout.eq.0) go to 320
   b(1)=0
   b(2)=efmean
   b(3)=0
   b(4)=0
   b(5)=ngn
   b(6)=0
   ibase=6
   ip=0
   do 310 ig=1,ngn
      ip=ip+1
      b(ibase+ip)=csig(ig,ix)
      if (ip.lt.npage.and.ig.lt.ngn) go to 310
      if (ibase.eq.0) go to 300
      call listio(0,nout,0,b,nb,nwds)
      ibase=0
      ip=0
      go to 310
  300 call moreio(0,nout,0,b,nb,ip)
      ip=0
  310 continue
      call asend(nout,0)
  320 continue

   !--print data in columns.
   mt=mts(1)
   write(nsyso,'(/,'' table of multigroup data'',//,&
     &'' group   lower       group     chi        chi        chi'',/,&
     &''  no.    energy      flux  '',4x,a2,i3,''     gendf'',&
     &''      endf'')') hmt,mt
   write(nsyso,'('' -----   ------      ----- '',4x,3(2a5,2x))')&
     (uline,i=1,6)
   do ig=1,ngn
      c(1)=csig(ig,1)
      write(nsyso,'(i5,1p,6e12.4)') ig,egn(ig),cflx(ig),c(1),chig(ig),&
        chie(ig)
   enddo
   if (mffis.ne.6.or.igflag.eq.0) then
      write(nsyso,'(/'' chi (mt column) = endf spectrum at efmean ='',&
        &1p,e11.4,'' eV (relative covariances, output tape);''/&
        &'' chi gendf printed for comparison'')') efmean
   else
      write(nsyso,'(/'' chi (mt column) = gendf mf6 matrix, incident'',&
        &'' group of efmean ='',1p,e11.4,'' eV (relative'',&
        &'' covariances, output tape);''/'' chi endf (spectrum at'',&
        &'' efmean) printed for comparison'')') efmean
   endif
   deallocate(chig,chie)
   if (nout.ne.0) call afend(nout,0)

   return
   end subroutine fssigc

   subroutine rdchi(matd,b,chi)
   !--------------------------------------------------------------------
   ! Read the fission spectrum (chi).
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides repoz
   ! externals
   integer::matd
   real(kr)::b(*),chi(*)
   ! internals
   integer::ngt,i,jg,nb,nwds

   !--set up header record
   call repoz(ngout)
   call findf(matd,5,18,ngout)
   call contio(ngout,0,0,b,nb,nwds)
   ngt=n2h
   do i=1,ngt
      chi(i)=0
   enddo

   !--retrieve desired chi
   jg=0
   do while (jg.lt.ngt)
      call listio(ngout,0,0,b,nb,nwds)
      jg=n2h
      chi(jg)=b(8)
   enddo

   return
   end subroutine rdchi

   subroutine ggrmat(e,sigp,a,npnls,valspi)
   !--------------------------------------------------------------------
   ! Calculates R-matrix (Reich-Moore) cross sections contributions
   ! at energy e for one resonance
   !--------------------------------------------------------------------
   use physics ! provides pi, amassn
   ! externals
   integer::npnls
   real(kr)::e,sigp(4),a(*),valspi
   ! internals
   integer::i,inow,nlsmax,l,inowb,nrs,ncyc,ll
   integer::numj,jjl,jj,in,j
   integer::idone,iskip,kkkkkk,kchanl,kpstv,kngtv
   real(kr)::awri,aw,spi,gjd,k,pifac,rho,rhoc
   real(kr)::gfa,gfb,gf,se,pe,phi,phid,p1,p2,fl
   real(kr)::ajmax,ajc,gj,aj,dum1
   real(kr)::er,gn,gg,per,a1,a2,a3,den,de2,gg4
   real(kr)::t1,t2,t3,t4,termf,u11r,u11i,termt,termn
   real(kr)::dd,rr,ss,amag,rri,ssi,uur,uui,xx,termg
   real(kr)::r(3,3),s(3,3),ri(3,3),si(3,3)
   real(kr)::rt(3,3),st(3,3)
   integer::ic,itg,inowt,int0
   logical::cached,gfe,gft
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::quar=0.25e0_kr
   real(kr),parameter::haf=0.50e0_kr
   real(kr),parameter::uno=1
   real(kr),parameter::two=2
   real(kr),parameter::four=4
   real(kr),parameter::small=3.0e-4_kr
   real(kr),parameter::zero=0

   !--initialize
   do i=1,4
      sigp(i)=0
   enddo
   inow=1
   in=0

   !--retrieve nuclide information
   naps=nint(a(inow+5))
   awri=a(inow+12)
   ap=a(inow+7)
   aw=amassn*awri
   ra=rc1*aw**third+rc2
   if (naps.eq.1) ra=ap
   spi=a(inow+6)
   gjd=2*(2*spi+1)
   nls=nint(a(inow+10))

   !--calculate wave number(k),rho and rhocap at energy (e)
   arat=awri/(awri+1)
   k=cwaven*arat*sqrt(abs(e))
   pifac=pi/(k*k)
   rho=k*ra
   rhoc=k*ap
   gfa=0
   gfb=0
   gf=0
   inow=inow+12

   !--loop over l states
   nlsmax=nls
   if (npnls.lt.nlsmax) nlsmax=npnls
   do l=1,nlsmax
      inowb=inow
      nrs=nint(a(inow+5))
      ncyc=nint(a(inow+4))/nrs
      ll=nint(a(inow+2))
      apl=a(inow+1)
      rhoc=k*ap
      rho=k*ra
      if (apl.ne.zero) rhoc=k*apl
      if (apl.ne.zero.and.naps.eq.1) rho=k*apl

      !--calculate shift and penetration factors at cross section energy
      call efacts(ll,rho,se,dum1)
      pe=dum1
      call efacphi(ll,rhoc,phi)
      phid=phi
      p1=cos(2*phid)
      p2=sin(2*phid)

      !--loop over possible j values
      fl=ll
      ajmin=abs(abs(spi-fl)-haf)
      ajmax=spi+fl+haf
      numj=nint(ajmax-ajmin+1)
      ajc=ajmin-1
      if (ll.ne.0.and.(fl.gt.spi-haf.and.fl.le.spi)) then
         jjl=0
      else
         jjl=1
      endif
      do jj=1,numj
         inow=inowb
         ajc=ajc+1
         if ((abs(ajc-valspi).gt.0.01e0_kr.or.l.ne.npnls).and.&
              npnls.ne.99) then
            in=(inow+6)+nrs*6+nrs*3
            go to 180
         endif
         gj=(2*ajc+1)/gjd

         !--loop over possible channel spins
         kchanl=0
         idone=0
         do while (kchanl.lt.2.and.idone.eq.0)
            kchanl=kchanl+1
            inow=inowb
            kpstv=0
            kngtv=0
            !--initialize matricies
            do j=1,3
               do i=1,3
                  s(j,i)=0
                  r(j,i)=0
               enddo
            enddo

            !--loop over resonances
            ! modified (DLA, IAEA, 2 Dec 2026): with rmc_use (rpxlc12
            ! sensitivities) the sums without the perturbed resonance
            ! rmc_res are stored (rmc_fill) or taken from rmc_v, and the
            ! term of that resonance is added last; without rmc_use the
            ! loop is as before
            cached=.false.
            if (rmc_use.and..not.rmc_fill.and.rmc_pt.le.rmc_npt) then
               if (rmc_e(rmc_pt).eq.e) cached=.true.
            endif
            ic=(kchanl-1)*15
            do j=1,3
               do i=1,3
                  rt(j,i)=0
                  st(j,i)=0
               enddo
            enddo
            gfe=.false.
            gft=.false.
            if (cached) then
               r(1,1)=rmc_v(ic+1,rmc_pt)
               r(1,2)=rmc_v(ic+2,rmc_pt)
               r(1,3)=rmc_v(ic+3,rmc_pt)
               r(2,2)=rmc_v(ic+4,rmc_pt)
               r(3,3)=rmc_v(ic+5,rmc_pt)
               r(2,3)=rmc_v(ic+6,rmc_pt)
               s(1,1)=rmc_v(ic+7,rmc_pt)
               s(1,2)=rmc_v(ic+8,rmc_pt)
               s(1,3)=rmc_v(ic+9,rmc_pt)
               s(2,2)=rmc_v(ic+10,rmc_pt)
               s(3,3)=rmc_v(ic+11,rmc_pt)
               s(2,3)=rmc_v(ic+12,rmc_pt)
               kpstv=nint(rmc_v(ic+13,rmc_pt))
               kngtv=nint(rmc_v(ic+14,rmc_pt))
               gfe=rmc_v(ic+15,rmc_pt).ne.zero
               inow=inow+6+nrs*ncyc
               in=inowb+6+nrs*6+nrs*3
               if (rmc_in.gt.0) then
                  itg=1
                  inowt=rmc_res
                  int0=rmc_in
                  call rmterm(a,inowt,int0,e,pe,ajc,kchanl,rt,st,gft,quar,haf)
               endif
            else
            inow=inow+6
            in=inow+nrs*6
            do i=1,nrs
               if (rmc_use.and.inow.eq.rmc_res) then
                  if (rmc_fill) rmc_in=in
                  call rmterm(a,inow,in,e,pe,ajc,kchanl,rt,st,gft,quar,haf)
                  aj=abs(a(inow+1))
                  if (abs(aj-ajc).le.quar) then
                     if (a(inow+1).lt.zero) kngtv=kngtv+1
                     if (a(inow+1).gt.zero) kpstv=kpstv+1
                  endif
                  inow=inow+ncyc
                  in=in+3
                  cycle
               endif
               aj=abs(a(inow+1))

         !--select only resonances with current j value
               if (abs(aj-ajc).le.quar) then
                  if (a(inow+1).lt.zero) kngtv=kngtv+1
                  if (a(inow+1).gt.zero) kpstv=kpstv+1
                  iskip=0
                  if (kchanl.eq.1.and.a(inow+1).lt.zero) iskip=1
                  if (kchanl.eq.2.and.a(inow+1).gt.zero) iskip=1
                  if (iskip.eq.0) then
                     !--retrieve parameters
                     er=a(inow)
                     gn=a(inow+2)
                     gg=a(inow+3)
                     gfa=a(inow+4)
                     gfb=a(inow+5)
                     per=a(in+1)
                     a1=sqrt(gn*pe/per)
                     a2=0
                     if (gfa.ne.zero) a2=sqrt(abs(gfa))
                     if (gfa.lt.zero) a2=-a2
                     a3=0
                     if (gfb.ne.zero) a3=sqrt(abs(gfb))
                     if (gfb.lt.zero) a3=-a3
                     !--compute energy factors
                     diff=er-e
                     den=diff*diff+quar*gg*gg
                     de2=haf*diff/den
                     gg4=quar*gg/den
                     !--calculate r-function, or
                     !  calculate upper triangular matrix terms
                     r(1,1)=r(1,1)+gg4*a1*a1
                     s(1,1)=s(1,1)-de2*a1*a1
                     if (gfa.ne.zero.or.gfb.ne.zero) then
                        r(1,2)=r(1,2)+gg4*a1*a2
                        s(1,2)=s(1,2)-de2*a1*a2
                        r(1,3)=r(1,3)+gg4*a1*a3
                        s(1,3)=s(1,3)-de2*a1*a3
                        r(2,2)=r(2,2)+gg4*a2*a2
                        s(2,2)=s(2,2)-de2*a2*a2
                        r(3,3)=r(3,3)+gg4*a3*a3
                        s(3,3)=s(3,3)-de2*a3*a3
                        r(2,3)=r(2,3)+gg4*a2*a3
                        s(2,3)=s(2,3)-de2*a2*a3
                        gf=1
                        gfe=.true.
                     endif
                  endif
               endif
               inow=inow+ncyc
               in=in+3
            enddo

            if (rmc_use.and.rmc_fill) then
               if (rmc_pt.gt.rmc_npt) call rmcgrow(rmc_pt)
               rmc_e(rmc_pt)=e
               rmc_v(ic+1,rmc_pt)=r(1,1)
               rmc_v(ic+2,rmc_pt)=r(1,2)
               rmc_v(ic+3,rmc_pt)=r(1,3)
               rmc_v(ic+4,rmc_pt)=r(2,2)
               rmc_v(ic+5,rmc_pt)=r(3,3)
               rmc_v(ic+6,rmc_pt)=r(2,3)
               rmc_v(ic+7,rmc_pt)=s(1,1)
               rmc_v(ic+8,rmc_pt)=s(1,2)
               rmc_v(ic+9,rmc_pt)=s(1,3)
               rmc_v(ic+10,rmc_pt)=s(2,2)
               rmc_v(ic+11,rmc_pt)=s(3,3)
               rmc_v(ic+12,rmc_pt)=s(2,3)
               rmc_v(ic+13,rmc_pt)=kpstv
               rmc_v(ic+14,rmc_pt)=kngtv
               rmc_v(ic+15,rmc_pt)=0
               if (gfe) rmc_v(ic+15,rmc_pt)=1
            endif
            endif
            if (rmc_use) then
               do j=1,3
                  do i=1,3
                     r(j,i)=r(j,i)+rt(j,i)
                     s(j,i)=s(j,i)+st(j,i)
                  enddo
               enddo
               if (gfe.or.gft) gf=1
            endif

            !--take care of channel spin per the sign of aj:
            !    kkkkkk = 0 => do not add anything in here;
            !    kkkkkk = 1 => add resonance contribution but not
            !                  extra hard-sphere;
            !    kkkkkk = 2 => add resonance plus hard-sphere phase
            !                  shift contribution.
            kkkkkk = 0
            if (kchanl.eq.1) then
               if (kpstv.gt.0) then
                  if (kngtv.eq.0) then
                     if (jj.gt.jjl.and.jj.lt.numj) then
                        kkkkkk=2
                     else
                        kkkkkk=1
                     endif
                  else if (kngtv.gt.0) then
                     kkkkkk=1
                  endif
               else if (kpstv.eq.0) then
                  if (kngtv.eq.0) then
                     if (jj.gt.jjl.and.jj.lt.numj) then
                        kkkkkk=2
                     else
                        kkkkkk=1
                     endif
                  else if (kngtv.gt.0) then
                     kkkkkk=0
                  endif
               endif
            else if (kchanl.eq.2) then
               if (kpstv.gt.0) then
                  if (kngtv.eq.0) then
                  else if (kngtv.gt.0) then
                     kkkkkk=1
                  endif
               else if (kpstv.eq.0) then
                  if (kngtv.eq.0) then
                  else if (kngtv.gt.0) then
                     if (jj.gt.jjl.and.jj.lt.numj) then
                        kkkkkk=2
                     else
                        kkkkkk=1
                     endif
                  endif
               endif
            endif
            if (kkkkkk.ne.0) then

               !--r-matrix path -- make symmetric matrix
               if (gf.ne.zero) then
                  r(1,1)=uno+r(1,1)
                  r(2,2)=uno+r(2,2)
                  r(3,3)=uno+r(3,3)
                  r(2,1)=r(1,2)
                  s(2,1)=s(1,2)
                  r(3,1)=r(1,3)
                  s(3,1)=s(1,3)
                  r(3,2)=r(2,3)
                  s(3,2)=s(2,3)

                  !--invert the complex matrix
                  call efrobns(r,s,ri,si)

                  !--fission term for r-matrix path
                  t1=ri(1,2)
                  t2=si(1,2)
                  t3=ri(1,3)
                  t4=si(1,3)
                  termf=four*gj*(t1*t1+t2*t2+t3*t3+t4*t4)
                  u11r=p1*(two*ri(1,1)-uno)+two*p2*si(1,1)
                  u11i=p2*(uno-two*ri(1,1))+two*p1*si(1,1)
                  termt=two*gj*(uno-u11r)
                  termn=gj*((uno-u11r)**2+u11i**2)

               !--r-function path
               else
                  dd=r(1,1)
                  rr=uno+dd
                  ss=s(1,1)
                  amag=rr**2+ss**2
                  rri=rr/amag
                  ssi=-ss/amag
                  uur=p1*(two*rri-uno)+two*p2*ssi
                  uui=p2*(uno-two*rri)+two*p1*ssi
                  if (abs(dd).lt.small.and.abs(phid).lt.small) then
                     xx=2*dd
                     xx=xx+2*(dd*dd+ss*ss+phid*phid+p2*ss)
                     xx=xx-2*phid*phid*(dd*dd+ss*ss)
                     xx=xx/amag
                     termt=two*gj*xx
                     termn=gj*(xx**2+uui**2)
                  else
                     termt=two*gj*(uno-uur)
                     termn=gj*((uno-uur)**2+uui**2)
                  endif
                  termf=0
               endif

               !--cross section contributions
               if (kkkkkk.eq.2) then
                  termn=termn+two*gj*(1-p1)
                  termt=termt+two*gj*(1-p1)
               endif
               termg=termt-termf-termn
               sigp(2)=sigp(2)+termn
               sigp(4)=sigp(4)+termg
               sigp(3)=sigp(3)+termf
               sigp(1)=sigp(1)+termt
            endif
         enddo
  180    continue
      enddo
      inow=in
   !--continue loop over l values
   enddo

   !--calculate final cross sections and store for return
   sigp(1)=pifac*sigp(1)
   sigp(2)=pifac*sigp(2)
   sigp(3)=pifac*sigp(3)
   sigp(4)=pifac*sigp(4)

   return
   end subroutine ggrmat

   subroutine ggmlbw(e,sigp,a)
   !--------------------------------------------------------------------
   ! Calculates Multievel Breit-Wigner cross sections at energy e
   ! for one section (one isotope, one energy range).
   ! Based on "csmlbw" routine in reconr.
   !--------------------------------------------------------------------
   use physics ! provide pi, amassn
   use util ! provides error (DLA, IAEA, 2 Dec 2026)
   ! externals
   real(kr)::e,sigp(4),a(*)
   ! internals
   integer::i,inow,nrs,lrx,in,j,ii,l,ll
   real(kr)::awri,aw,den,k,pifac,rho,rhoc
   real(kr)::qx,pec,rhop,sec,phi,cos2p,sin2p,sum,fl,ajmax
   real(kr)::aj,er,gn,gg,gf,ser,per,rper,gc,erp,edelt
   real(kr)::gne,gx,gtt,x,comfac,add,se,pe
   real(kr)::sigj(10,2),gj(10)
   real(kr)::sjt(10,2),sp3,sp4,tp3,tp4
   integer::ic
   logical::cached
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr
   real(kr),parameter::half=0.5e0_kr

   !--initialize
   do i=1,4
      sigp(i)=0
   enddo
   inow=1

   !--retrieve nuclide information
   naps=nint(a(inow+5))
   awri=a(inow+12)
   ap=a(inow+7)
   aw=amassn*awri
   ra=rc1*aw**third+rc2
   if (naps.eq.1) ra=ap
   spi=a(inow+6)
   den=4*spi+2
   nls=nint(a(inow+10))

   !--calculate wave number(k),rho and rhocap at energy (e)
   arat=awri/(awri+1)
   k=cwaven*arat*sqrt(abs(e))
   pifac=pi/(k*k)
   rho=k*ra
   rhoc=k*ap
   inow=inow+12

   ! (DLA, IAEA, 2 Dec 2026) cache without the perturbed resonance, see rmc_use
   cached=.false.
   if (rmc_use.and..not.rmc_fill.and.rmc_pt.le.rmc_npt) then
      if (rmc_e(rmc_pt).eq.e) cached=.true.
   endif
   sp3=0
   sp4=0
   tp3=0
   tp4=0
   ic=2

   !--loop over l states
   do l=1,nls
      nrs=nint(a(inow+5))
      ll=nint(a(inow+2))
      qx=a(inow+1)
      lrx=nint(a(inow+3))
      call efacts(ll,rho,se,pe)
      pec=0
      if (lrx.ne.0) then
         rhop=cwaven*arat*sqrt(abs(e+qx))*ra
         call efacts(ll,rhop,sec,pec)
      endif
      call efacphi(ll,rhoc,phi)
      cos2p=1-cos(2*phi)
      sin2p=sin(2*phi)
      sum=0
      fl=ll
      ajmin=abs(abs(spi-fl)-half)
      ajmax=spi+fl+half
      nj=nint(ajmax-ajmin+1)
      aj=ajmin
      do i=1,nj
         gj(i)=(2*aj+1)/den
         aj=aj+1
         sum=sum+gj(i)
      enddo
      diff=2*fl+1-sum
      do ii=1,2
         do i=1,nj
            sigj(i,ii)=0
         enddo
      enddo
      inow=inow+6
      in=inow+nrs*6
      do ii=1,2
         do i=1,nj
            sjt(i,ii)=0
         enddo
      enddo
      if (ic+2*nj.gt.rmc_nw) call error('ggmlbw','rmc_nw too small',' ')

      !--loop over all resonances
      if (cached) then
         do i=1,nj
            sigj(i,1)=rmc_v(ic+i,rmc_pt)
            sigj(i,2)=rmc_v(ic+nj+i,rmc_pt)
         enddo
         if (rmc_res.ge.inow.and.rmc_res.lt.inow+nrs*6) then
            call mlterm(a,rmc_res,rmc_in,e,se,pe,pec,ajmin,gj,sjt,tp3,tp4)
         endif
         inow=inow+nrs*6
         in=in+nrs*3
      else
      do i=1,nrs
         if (rmc_use.and.inow.eq.rmc_res) then
            if (rmc_fill) rmc_in=in
            call mlterm(a,inow,in,e,se,pe,pec,ajmin,gj,sjt,tp3,tp4)
            in=in+3
            inow=inow+6
            cycle
         endif
         er=a(inow)
         j=nint(a(inow+1)-ajmin+1)
         gn=a(inow+3)
         gg=a(inow+4)
         gf=a(inow+5)
         ser=a(in)
         per=a(in+1)
         rper=1/per
         gc=a(in+2)
         in=in+3
         inow=inow+6
         erp=er+gn*(ser-se)*rper/2
         edelt=e-erp
         gne=gn*pe*rper
         gx=gg+gf
         gtt=gne+gx
         gtt=gtt+gc*pec
         x=2*edelt/gtt
         comfac=2*gne/gtt/(1+x*x)
         sigj(j,1)=sigj(j,1)+comfac
         sigj(j,2)=sigj(j,2)+comfac*x
         comfac=comfac*gj(j)/gtt
         if (rmc_use) then
            sp3=sp3+comfac*gf
            sp4=sp4+comfac*gg
         else
            sigp(3)=sigp(3)+comfac*gf
            sigp(4)=sigp(4)+comfac*gg
         endif
      enddo
      if (rmc_use.and.rmc_fill) then
         if (rmc_pt.gt.rmc_npt) call rmcgrow(rmc_pt)
         do i=1,nj
            rmc_v(ic+i,rmc_pt)=sigj(i,1)
            rmc_v(ic+nj+i,rmc_pt)=sigj(i,2)
         enddo
      endif
      endif
      ic=ic+2*nj
      if (rmc_use) then
         do i=1,nj
            sigj(i,1)=sigj(i,1)+sjt(i,1)
            sigj(i,2)=sigj(i,2)+sjt(i,2)
         enddo
      endif
      do j=1,nj
         add=gj(j)*((cos2p-sigj(j,1))**2+(sin2p+sigj(j,2))**2)
         sigp(2)=sigp(2)+add
      enddo
      sigp(2)=sigp(2)+2*diff*cos2p
      inow=in
   enddo

   if (rmc_use) then
      if (cached) then
         sp3=rmc_v(1,rmc_pt)
         sp4=rmc_v(2,rmc_pt)
      else if (rmc_fill) then
         rmc_e(rmc_pt)=e
         rmc_v(1,rmc_pt)=sp3
         rmc_v(2,rmc_pt)=sp4
      endif
      sigp(3)=sp3+tp3
      sigp(4)=sp4+tp4
   endif

   !--construct the final cross sections
   sigp(2)=sigp(2)*pifac
   sigp(3)=sigp(3)*2*pifac
   sigp(4)=sigp(4)*2*pifac
   sigp(1)=sigp(2)+sigp(3)+sigp(4)

   return
   end subroutine ggmlbw

   subroutine ggslbw(e,sigp,a)
   !--------------------------------------------------------------------
   ! added (DLA, IAEA, 2 Dec 2026): Single-level Breit-Wigner cross
   ! sections at energy e (0 K) for one section, for the sensitivities
   ! of rpxlc12 (lcomp=1 or 2) with lrf=1.  Before, rpendf computed
   ! nothing for lrf=1 (sig1 not set: NaN covariances, no message).
   ! No real evaluated file uses lrf=1 with lcomp=1 or 2 (ENDF/B-VIII.1,
   ! JEFF-4.0, JENDL-5, FENDL-3.2d and TENDL-2025 checked); the
   ! ENDF-6 manual (Appendix D, SLBW) and the endf-parserpy recipes
   ! were followed, with the zero-temperature line shape of csslbw in
   ! reconr.  The data are read from a(*) as stored by rpxlc12 (layout
   ! of ggmlbw: 6 words per resonance, then ser, per, gc per
   ! resonance).  Only local variables are set (no module variable is
   ! changed, no rmc cache), so the other routines are not affected.
   !--------------------------------------------------------------------
   use physics ! provides pi,amassn
   ! externals
   real(kr)::e,sigp(4),a(*)
   ! internals
   integer::i,inow,in,l,nls1,nrs,ll,lrx,naps1
   real(kr)::awri,aw,ap1,ra1,spi1,arat1,k,pifac,rho,rhoc,rhop
   real(kr)::qx,se,pe,sec,pec,phi,cos2p,sin2p,sinsq,spot
   real(kr)::er,aj,gn,gg,gf,ser,per,rper,gc,gx,gj,erp,edelt,gne,gtt
   real(kr)::comfac
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr

   do i=1,4
      sigp(i)=0
   enddo
   inow=1
   naps1=nint(a(inow+5))
   awri=a(inow+12)
   ap1=a(inow+7)
   aw=amassn*awri
   ra1=rc1*aw**third+rc2
   if (naps1.eq.1) ra1=ap1
   spi1=a(inow+6)
   nls1=nint(a(inow+10))
   arat1=awri/(awri+1)
   k=cwaven*arat1*sqrt(abs(e))
   pifac=pi/(k*k)
   rho=k*ra1
   rhoc=k*ap1
   inow=inow+12

   do l=1,nls1
      nrs=nint(a(inow+5))
      ll=nint(a(inow+2))
      qx=a(inow+1)
      lrx=nint(a(inow+3))
      call efacts(ll,rho,se,pe)
      pec=0
      if (lrx.ne.0) then
         rhop=cwaven*arat1*sqrt(abs(e+qx))*ra1
         call efacts(ll,rhop,sec,pec)
      endif
      call efacphi(ll,rhoc,phi)
      cos2p=cos(2*phi)
      sin2p=sin(2*phi)
      sinsq=(sin(phi))**2
      spot=4*(2*ll+1)*pifac*sinsq
      inow=inow+6
      in=inow+nrs*6
      do i=1,nrs
         er=a(inow)
         aj=a(inow+1)
         gn=a(inow+3)
         gg=a(inow+4)
         gf=a(inow+5)
         ser=a(in)
         per=a(in+1)
         rper=1/per
         gc=a(in+2)
         in=in+3
         inow=inow+6
         gx=gg+gf
         gj=(2*aj+1)/(4*spi1+2)
         erp=er+gn*(ser-se)*rper/2
         edelt=e-erp
         gne=gn*pe*rper
         gtt=gne+gx+gc*pec
         comfac=pifac*gj*gne/(edelt**2+gtt*gtt/4)
         sigp(2)=sigp(2)+comfac*(gne*cos2p-2*gx*sinsq+2*edelt*sin2p)
         sigp(3)=sigp(3)+comfac*gf
         sigp(4)=sigp(4)+comfac*gg
      enddo
      sigp(2)=sigp(2)+spot
      inow=in
   enddo
   sigp(1)=sigp(2)+sigp(3)+sigp(4)
   return
   end subroutine ggslbw

   subroutine mlterm(a,inow,in,e,se,pe,pec,ajmin,gj,sjt,tp3,tp4)
   !--------------------------------------------------------------------
   ! MLBW terms of one resonance (record a(inow), a(in)), as in ggmlbw;
   ! used for the perturbed resonance of rpxlc12 (DLA, IAEA, 2 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::inow,in
   real(kr)::a(*),e,se,pe,pec,ajmin,gj(10),sjt(10,2),tp3,tp4
   ! internals
   integer::j
   real(kr)::er,gn,gg,gf,ser,per,rper,gc,erp,edelt,gne,gx,gtt,x,comfac
   er=a(inow)
   j=nint(a(inow+1)-ajmin+1)
   gn=a(inow+3)
   gg=a(inow+4)
   gf=a(inow+5)
   ser=a(in)
   per=a(in+1)
   rper=1/per
   gc=a(in+2)
   erp=er+gn*(ser-se)*rper/2
   edelt=e-erp
   gne=gn*pe*rper
   gx=gg+gf
   gtt=gne+gx
   gtt=gtt+gc*pec
   x=2*edelt/gtt
   comfac=2*gne/gtt/(1+x*x)
   sjt(j,1)=sjt(j,1)+comfac
   sjt(j,2)=sjt(j,2)+comfac*x
   comfac=comfac*gj(j)/gtt
   tp3=tp3+comfac*gf
   tp4=tp4+comfac*gg
   return
   end subroutine mlterm

   subroutine rmterm(a,inow,in,e,pe,ajc,kchanl,r,s,gft,quar,haf)
   !--------------------------------------------------------------------
   ! Reich-Moore R-matrix terms of one resonance (record a(inow),
   ! a(in)), as in ggrmat, for the current j value ajc and channel
   ! spin kchanl; used for the perturbed resonance of rpxlc12
   ! (DLA, IAEA, 2 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::inow,in,kchanl
   real(kr)::a(*),e,pe,ajc,r(3,3),s(3,3),quar,haf
   logical::gft
   ! internals
   real(kr)::aj,er,gn,gg,gfa,gfb,per,a1,a2,a3,diff,den,de2,gg4
   real(kr),parameter::zero=0
   aj=abs(a(inow+1))
   if (abs(aj-ajc).gt.quar) return
   if (kchanl.eq.1.and.a(inow+1).lt.zero) return
   if (kchanl.eq.2.and.a(inow+1).gt.zero) return
   er=a(inow)
   gn=a(inow+2)
   gg=a(inow+3)
   gfa=a(inow+4)
   gfb=a(inow+5)
   per=a(in+1)
   a1=sqrt(gn*pe/per)
   a2=0
   if (gfa.ne.zero) a2=sqrt(abs(gfa))
   if (gfa.lt.zero) a2=-a2
   a3=0
   if (gfb.ne.zero) a3=sqrt(abs(gfb))
   if (gfb.lt.zero) a3=-a3
   diff=er-e
   den=diff*diff+quar*gg*gg
   de2=haf*diff/den
   gg4=quar*gg/den
   r(1,1)=r(1,1)+gg4*a1*a1
   s(1,1)=s(1,1)-de2*a1*a1
   if (gfa.ne.zero.or.gfb.ne.zero) then
      r(1,2)=r(1,2)+gg4*a1*a2
      s(1,2)=s(1,2)-de2*a1*a2
      r(1,3)=r(1,3)+gg4*a1*a3
      s(1,3)=s(1,3)-de2*a1*a3
      r(2,2)=r(2,2)+gg4*a2*a2
      s(2,2)=s(2,2)-de2*a2*a2
      r(3,3)=r(3,3)+gg4*a3*a3
      s(3,3)=s(3,3)-de2*a3*a3
      r(2,3)=r(2,3)+gg4*a2*a3
      s(2,3)=s(2,3)-de2*a2*a3
      gft=.true.
   endif
   return
   end subroutine rmterm

   subroutine rmcgrow(n)
   !--------------------------------------------------------------------
   ! enlarge the rmc cache to hold point n (DLA, IAEA, 2 Dec 2026)
   !--------------------------------------------------------------------
   integer::n
   integer::nn
   real(kr),dimension(:,:),allocatable::tv
   real(kr),dimension(:),allocatable::te
   nn=max(2*rmc_npt,n,20000)
   allocate(tv(rmc_nw,nn))
   allocate(te(nn))
   tv=0
   te=-1
   if (rmc_npt.gt.0) then
      tv(:,1:rmc_npt)=rmc_v(:,1:rmc_npt)
      te(1:rmc_npt)=rmc_e(1:rmc_npt)
      deallocate(rmc_v)
      deallocate(rmc_e)
   endif
   call move_alloc(tv,rmc_v)
   call move_alloc(te,rmc_e)
   rmc_npt=nn
   return
   end subroutine rmcgrow

   subroutine ssmlbw(e,sigp,a,aa)
   !--------------------------------------------------------------------
   ! Calculate Multilevel Breit-Wigner cross section contributions
   ! at energy e for one resonance
   !--------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   real(kr)::e,sigp(4),a(6),aa(3)
   !internals
   integer::i,ii,j
   real(kr)::k,pifac,rho,rhoc,se,pe,pec,phi,cos2p,sin2p
   real(kr)::er,gn,gg,gf,ser,per,rper,gc,erp,edelt
   real(kr)::gne,gx,gtt,x,comfac
   real(kr)::sigj(10,2)

   !-initialize
   do i=1,4
      sigp(i)=0
   enddo

   !--compute cross sections for this energy
   k=cwaven*arat*sqrt(abs(e))
   pifac=pi/(k*k)
   rho=k*ra
   rhoc=k*ap

   !--calculate shift and penetration factors at cross section energy
   call efacts(ll,rho,se,pe)
   pec=0
   call efacphi(ll,rhoc,phi)
   cos2p=1-cos(2*phi)
   sin2p=sin(2*phi)
   do ii=1,2
      do i=1,10
         sigj(i,ii)=0
      enddo
   enddo

   !--retrieve resonance pararameters
   er=a(1)
   j=nint(a(2)-ajmin+1)
   gn=a(4)
   gg=a(5)
   gf=a(6)
   ser=aa(1)
   per=aa(2)
   rper=1/per
   gc=aa(3)
   erp=er+gn*(ser-se)*rper/2
   edelt=e-erp

   !--calculate the neutron widths at e
   gne=gn*pe*rper
   gx=gg+gf
   gtt=gne+gx
   gtt=gtt+gc*pec
   x=2*edelt/gtt

   !--common calculational factor
   comfac=2*gne/gtt/(1+x*x)

   !--elastic components
   sigj(j,1)=sigj(j,1)+comfac
   sigj(j,2)=sigj(j,2)+comfac*x
   comfac=comfac*gj(j)/gtt

   !--fission
   sigp(3)=sigp(3)+comfac*gf

   !--capture
   sigp(4)=sigp(4)+comfac*gg

   !--complete cross sections
   do j=1,nj
      sigp(2)=sigp(2)+gj(j)*((cos2p-sigj(j,1))**2+(sin2p+sigj(j,2))**2)
   enddo
   sigp(2)=sigp(2)+2*diff*cos2p
   sigp(2)=sigp(2)*pifac
   sigp(3)=sigp(3)*2*pifac
   sigp(4)=sigp(4)*2*pifac
   sigp(1)=sigp(2)+sigp(3)+sigp(4)

   return
   end subroutine ssmlbw

   subroutine ssslbw(e,sigp,a,aa)
   !--------------------------------------------------------------------
   ! Calculates Single Level Breit-Wigner cross sections at energy e
   ! for one resonance.
   !--------------------------------------------------------------------
   use physics ! provide pi
   ! externals
   real(kr)::e,sigp(4),a(*),aa(*)
   ! internals
   integer::i
   real(kr)::k,pifac,rho,rhoc,se,pe,pec,phi,cos2p,sin2p,sinsq
   real(kr)::spot,er,aj,gn,gg,gf,ser,per,rper,gc,gx,gj,erp
   real(kr)::edelt,gne,gtt,comfac

   !--initialize
   do i=1,4
      sigp(i)=0
   enddo

   !--retrieve resonance parameters
   k=cwaven*arat*sqrt(abs(e))
   pifac=pi/(k*k)
   rho=k*ra
   rhoc=k*ap
   call efacts(ll,rho,se,pe)
   pec=0
   call efacphi(ll,rhoc,phi)
   cos2p=cos(2*phi)
   sin2p=sin(2*phi)
   sinsq=(sin(phi))**2
   spot=4*(2*ll+1)*pifac*sinsq
   er=a(1)
   aj=a(2)
   gn=a(4)
   gg=a(5)
   gf=a(6)
   ser=aa(1)
   per=aa(2)
   rper=1/per
   gc=aa(3)
   gx=gg+gf
   gj=(2*aj+1)*spifac/2
   erp=er+gn*(ser-se)*rper/2
   edelt=e-erp
   gne=gn*pe*rper
   gtt=gne+gx
   gtt=gtt+gc*pec
   comfac=pifac*gj*gne/(edelt**2+gtt*gtt/4)

   !--compute cross sections for temp=0.
   !--elastic
   sigp(2)=sigp(2)+comfac*(gne*cos2p-2*gx*sinsq+2*edelt*sin2p)
   sigp(2)=sigp(2)+spot
   !--fission
   sigp(3)=sigp(3)+comfac*gf
   !--capture
   sigp(4)=sigp(4)+comfac*gg
   !--total
   sigp(1)=sigp(2)+sigp(3)+sigp(4)

   return
   end subroutine ssslbw

   subroutine ggunr1(e,sigp,a,amur,mxlru2)
   !--------------------------------------------------------------------
   ! Unresolved resonance region (format 1).
   ! Single Level Breit-Wigner formalism.
   ! Energy dependent parameters.
   ! Parameter interpolation is always used.
   !--------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   integer::mxlru2
   real(kr)::e,a(*),sigp(4),amur(3,mxlru2)
   !internals
   integer::i,j,nlru2,inow,l,mu,nu,lamda,ll,njs
   real(kr)::awri,aw,const
   real(kr)::dx,aj,gnox,ggx,gfx,gxx,amun,gj,e2,k,rho,rhoc
   real(kr)::vl,ps,spot,gnx,den,temp,terg,ters,terf,gs,gc,gff,add
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=0.333333333e0_kr

   !--initialize
   do i=2,4
      sigp(i)=0
   enddo
   spi=a(1)
   ap=a(2)
   nls=nint(a(5))
   nlru2=0
   inow=7
   vl=0.
   ps=0.
   spot=0.

   !--do loop over all l states
   do l=1,nls
      awri=a(inow)
      ll=nint(a(inow+2))
      njs=nint(a(inow+5))
      arat=awri/(awri+1)
      aw=awri*amassn
      ra=rc1*aw**third+rc2
      const=(2*pi**2)/(cwaven*arat)**2
      inow=inow+6

      !--do loop over all j states
      do j=1,njs
         dx=a(inow)
         aj=a(inow+1)
         gnox=a(inow+2)
         ggx=a(inow+3)
         gfx=a(inow+4)
         gxx=a(inow+5)
         nlru2=nlru2+1
         amun=amur(1,nlru2)
         mu=nint(amur(1,nlru2))
         nu=nint(amur(2,nlru2))
         lamda=nint(amur(3,nlru2))
         gj=(2*aj+1)/(4*spi+2)
         e2=sqrt(e)
         k=arat*e2*cwaven
         rho=k*ra
         rhoc=k*ap

         !--calculate penetrability (vl) and phase shift(ps)
         call eunfac(ll,rho,rhoc,amun,vl,ps)
         vl=vl*e2

         !--calculate potential scattering
         if (j.eq.1) spot=4*pi*(2*ll+1)*(sin(ps)/k)**2

         !--compute cross section contributions
         gnx=gnox*vl
         diff=gxx
         den=e*dx
         temp=const*gj*gnx/den
         terg=temp*ggx
         ters=temp*gnx
         terf=temp*gfx

         !--calculate fluctuation integrals
         call egnrl(gnx,gfx,ggx,mu,nu,lamda,gs,diff,1)
         call egnrl(gnx,gfx,ggx,mu,nu,lamda,gc,diff,2)
         call egnrl(gnx,gfx,ggx,mu,nu,lamda,gff,diff,3)
         gc=gc*terg
         gff=gff*terf
         gs=gs*ters

         !--add interference correction
         add=const*gj*2*gnx*sin(ps)**2
         add=add/(e*dx)
         gs=gs-add

         !--cross sections
         sigp(2)=sigp(2)+gs
         sigp(3)=sigp(3)+gff
         sigp(4)=sigp(4)+gc
         inow=inow+6
      enddo
      sigp(2)=sigp(2)+spot
   enddo

   !--calculate total
   sigp(1)=sigp(2)+sigp(3)+sigp(4)

   return
   end subroutine ggunr1

   subroutine covadd(iadd,imt,imtmax,ntape,nout)
   !--------------------------------------------------------------------
   !--------------------------------------------------------------------
   use util ! provides openz
   ! externals
   integer::iadd,imtmax,ntape,nout
   integer::imt(imtmax)
   !internals
   integer::i,mat,mf,mt,ii,i1,i2
   character(66)::dat
   character(44)::dat2
   character(22)::czaawr

   call openz(ntape,0)
   call openz(nout,1)

   do i=1,4
      if (i.ne.2) then
         read(ntape,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii
         write(nout,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii
      else
         read(ntape,'(a22,a44,i4,i2,i3,i5)')czaawr,dat2,mat,mf,mt,ii
         write(nout,'(a22,a44,i4,i2,i3,i5)')czaawr,dat2,mat,mf,mt,ii
      endif
   enddo

   read(ntape,'(a44,i11,i11,i4,i2,i3,i5)') dat2,i1,i2,mat,mf,mt,ii
   write(nout,'(a44,i11,i11,i4,i2,i3,i5)') dat2,i1,i2+iadd,mat,mf,mt,ii

   do i=1,i1+i2
      read(ntape,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii
      write(nout,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii
   enddo

   do i=1,iadd
      write(nout,'(22x,4i11,i4,i2,i3,i5)') 33,imt(i),4,0,mat,mf,mt,ii+i
   enddo

 1000 continue
   read(ntape,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii
   write(nout,'(a66,i4,i2,i3,i5)') dat,mat,mf,mt,ii

   if (mf.eq.32.and.mt.eq.0) then
      write(nout,'(66x,i4,i2,i3,i5)') mat,0,0,99999
      do i=1,iadd
         write(nout,'(a22,4i11,i4,i2,i3,i5)')&
           czaawr,0,0,0,1,mat,33,imt(i),1
         write(nout,'(2f11.1,4i11,i4,i2,i3,i5)')&
           0.,0.,0,imt(i),0,1,mat,33,imt(i),2
         write(nout,'(2f11.1,4i11,i4,i2,i3,i5)')&
           0.,0.,1,5,3,2,mat,33,imt(i),3
         write(nout,'(a33,33x,i4,i2,i3,i5)') &
           ' 1.000000-5 2.000000+7 0.000000+0',mat,33,imt(i),4
         write(nout,'(66x,i4,i2,i3,i5)') mat,33,0,99999
      enddo
   endif

   if (mat.eq.-1) return
   go to 1000

   end subroutine covadd

   subroutine lumpxs(mti,mtk,sig,sig1,b,scr2)
   !--------------------------------------------------------------------
   ! Read the cross sections of the component MTs for a lumped
   ! covariance MT.
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   ! externals
   integer::mti,mtk
   real(kr)::sig(*),sig1(*),b(*),scr2(*)
   ! internals
   integer::i,l,mtl,nmtl,loc,mtd,nb,nw,j,izero

   izero=0
   mtl=0
   l=0
   do while (mtl.ne.mti.and.l.lt.nlump)
      l=l+1
      mtl=lump(1+2*(l-1))
   enddo
   nmtl=lump(1+2*(l-1)+1)
   do i=1,nunion
      if (mti.eq.mtk) then
         sig(i)=0
      else
         sig1(i)=0
      endif
   enddo

   !--loop over component mts
   loc=nlmt*(l-1)
   do i=1,nmtl
      mtd=lmt(i+loc)
      call findf(matd,mfcov,mtd,nscr3)
      call contio(nscr3,0,0,scr2,nb,nw)
      za=c1h
      awr=c2h
      call rdsig(matd,mtd,izero,izero,b,scr2)
      do j=1,nunion
         if (mti.eq.mtk) then
            sig(j)=sig(j)+scr2(j)
         else
            sig1(j)=sig1(j)+scr2(j)
         endif
      enddo
   enddo

   return
   end subroutine lumpxs

   subroutine covout
   !--------------------------------------------------------------------
   ! Compute output covariances for all requested reactions (whether
   ! evaluated or derived) in the user-specified group structure.
   ! Output covariances are listed and/or written to a gendf tape.
   !
   ! Input union-group absolute covariances are read from unit nscr
   ! (see subroutine covcal).  Any non-zero input covariances for
   ! derived cross sections are ignored.  Coefficients relating
   ! derived and evaluated data reside in core at location a(ikxy).
   ! Fine-group energy bounds (iun), fluxes (iflx), and cross sections
   ! (isig) also reside in core. except for the trivial derivation case
   ! where both reactions ix and ixp are evaluated (isd=1), the entire
   ! nscr tape is read and a contribution to the output covariance is
   ! computed for each input reaction-pair.
   !
   !    ix,ixp = reaction indices (see array mts) of output reaction-
   !             pair (max. values = nmt,nmts)
   !    ig,igp = group indices of output reaction-pair (max. value =
   !             ngn)
   !    iy,iyp = reaction indices of current input reaction-pair (max.
   !             values = nmt,nmts)
   !    jg,jgp = group indices of current input reaction-pair (max.
   !             value = nunion)
   !
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides error,openz,repoz,timer,closz
   use endf ! provides endf routines and variables
   use mathm ! provides eigsym (DLA, IAEA, 1 Dec 2026)
   ! internals
   integer::nmts,nwds,i,ntape,nb,nw
   integer::ix,iabort,ixp,izero,izap
   integer::isd,k,nmt1h,nmt1d,mt1lst,mt1old,nm
   integer::mat1,mt1,mta,jg,ig,ibase,ia,iy,igp,kp
   integer::jgp,ig2lo,ng2,ip,istart,nc,nmd,iyp
   integer::nngn,ig1,ig2,ijk,j,ld0,ld1,ld,loc,iscr,jscr
   integer::n,ngn2,mtl,lmtold,nmtold,itp,ldlst,ldold
   integer::irpc,iupc
   integer::nsmall,igsm1,igsm2
   integer::nnegv,ignv1,ignv2,ncorr1,i1c,i2c,neig,nposv,ierg,nnege
   real(kr)::vnegm,rc,eigmn0,eigmx0,dreg,eigmx1
   integer::nabsv,igab1,igab2,nposv1,ierg1
   logical::diagb
   real(kr),dimension(:,:),allocatable::rcor
   ! ireg=2 (DLA, IAEA, 8 Dec 2026): nearest correlation matrix
   real(kr),dimension(:,:),allocatable::rncm
   logical::usencm
   integer::nitc,ierc
   real(kr)::distc,dcmxc,dshc
   real(kr),dimension(:),allocatable::weig
   integer,dimension(:),allocatable::ipv
   real(kr)::epsd
   integer::lfsh,lfs1
   integer,dimension(:),allocatable::lmt1,lmt2
   real(kr)::egtjg,egtjgp,time,denom
   character(60)::strng,strng2
   real(kr),dimension(:),allocatable::xmu
   real(kr),dimension(:),allocatable::alp
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:,:),allocatable::cova
   real(kr),dimension(:,:),allocatable::alsig,clflx
   real(kr),parameter::eps=1.e-20_kr
   real(kr),parameter::tiny34=1.e-30_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   !--allocate storage.
   nmts=nmt1
   nmt1d=nmt1
   nm=0
   mt1old=0
   mt1lst=0
   ldlst=-1
   ldold=-1
   iyp=0
   iy=0
   nmt1h=0
   ld0=0
   nmd=0
   nwds=10000000
   nngn=ngn*(ngn+1)/2
   ngn2=ngn*ngn
   allocate(scr(nwds))
   if (mf32.ne.0) then
      allocate(cff(nngn))
      allocate(cfg(ngn2))
      allocate(cgg(nngn))
      allocate(cee(nngn))
      allocate(cef(ngn2))
      allocate(ceg(ngn2))
      allocate(ctt(nngn))
      allocate(ufg(ngn2))
      allocate(uef(ngn2))
      allocate(ueg(ngn2))
      allocate(uff(nngn))
      allocate(ugg(nngn))
      allocate(uee(nngn))
      allocate(utt(nngn))
   endif
   allocate(cflx(ngn))
   if (mfcov.eq.34) then
      allocate(xmu(ngn))
      allocate(alsig(ngn,2))
      allocate(clflx(ngn,2))
   endif
   if (nlump.gt.0) then
      allocate(lmt1(nmtmax))
      allocate(lmt2(nmtmax))
   endif
   allocate(alp(nunion))
   allocate(csig(ngn,nmt1))
   allocate(cova(ngn,ngn))
   do i=1,ngn
      do j=1,nmt1
         csig(i,j)=0
      enddo
   enddo
   if (nlump.gt.0) then
      do i=1,nmtmax
         lmt1(i)=0
         lmt2(i)=0
      enddo
      k=0
      do i=1,nlump
         mtl=lump(1+2*(i-1))
         n=lump(1+2*(i-1)+1)
         loc=nlmt*(i-1)
         do j=1,n
            k=k+1
            mtd=lmt(loc+j)
            lmt1(k)=mtd
            lmt2(k)=mtl
         enddo
      enddo
      lmtold=lmt1(1)
      nmtold=0
      lmt1(k+1)=1000
   else
      lmtold=1000
   endif

   !--position new gout tape (if any) for output.
   call repoz(nscr1)
   if (nout.ne.0) then
      call repoz(nout)
      call repoz(ngout)
      nsh=0
      call repoz(nin)
      ntape=nin
      if (nin.eq.0) ntape=ngout
      ! write a tape id on nout
      call tpidio(ntape,0,0,scr,nb,nw)
      math=0
      mfh=0
      mth=0
      call tpidio(0,nout,0,scr,nb,nw)
      ! il0=2 (DLA, IAEA, 3 Dec 2026): nin is the fine-grid mf33 tape,
      ! not copied (other groups)
      if (nin.ne.0.and..not.(mfcov.eq.34.and.il0.eq.2)) then
         ! copy input covariance tape to nout
         call contio(nin,nout,0,scr,nb,nw)
         do
            call tomend(nin,nout,0,scr)
            call contio(nin,0,0,scr,nb,nw)
            if (math.eq.-1) exit
            call contio(0,nout,0,scr,nb,nw)
         enddo
      endif
   endif

   !--compute coarse-group cross sections.
   if (mfcov.eq.31) then
      call sigc(ngn,nmt1,nunion,csig,cflx,scr,un,flx,sig)
   else if (mfcov.eq.33) then
      call sigc(ngn,nmt1,nunion,csig,cflx,scr,un,flx,sig)
      if (nc1.gt.0) call covmt1(csig)  ! (DLA, IAEA, 30 Nov 2026)
      if (irespr.eq.0) then
         call resprp(nwds,cflx,scr,ngn)
      else if (irespr.eq.1) then
         call resprx(nwds,scr)
      endif
   else if (mfcov.eq.34) then
      call musigc(ngn,nmt1,nunion,csig,cflx,scr,un,flx,sig,alp)
      ! legord>1: joint matrix of the lab moments (DLA, IAEA, 1 Dec 2026)
      if (nlab34.gt.0) call cov34j
      do ijk=1,ngn
        xmu(ijk)=csig(ijk,1)
      enddo
   else if (mfcov.eq.35) then
      call fssigc(ngn,nmt1,nunion,csig,cflx,scr,un,flx,sig)
   else if (mfcov.eq.40) then
      call sigc(ngn,nmt1,nunion,csig,cflx,scr,un,flx,sig)
   endif
   call closz(nscr2)               !opened in covcal, finished with it now
   nwds=2*npage+50
   if (nwds.lt.ngn+6) nwds=ngn+6

   !--make a second copy of the fine-group covariance scratch tape
!   if (mf33.gt.0) then
      nscr2=12*imode
      call openz(nscr2,1)
      call repoz(nscr1)
      call repoz(nscr2)
      nsc=0
      call totend(nscr1,0,nscr2,scr)
      call repoz(nscr1)
      call repoz(nscr2)
!   endif

   !--loop over first reactions
   do 170 ix=1,nmt
   iabort=0
   mtd=mts(ix)
   izap=mzap(ix)

   !--write the head record for this section on nout
   math=matd
   mfh=mfcov
   if (mfh.eq.31) mfh=33
   if (nlump.gt.0.and.lmtold.lt.mts(ix)) then
      do while (lmtold.lt.mts(ix))
         mth=lmtold
         scr(1)=za
         if (mfcov.ne.40) then
            scr(2)=awr
         else
            scr(2)=c2zap(ix)
         endif
         scr(3)=0
         scr(4)=lmt2(nmtold+1)
         scr(5)=0
         scr(6)=0
         call contio(0,nout,0,scr,nb,nw)
         call asend(nout,0)
         nmtold=nmtold+1
         lmtold=lmt1(nmtold+1)
      enddo
   endif
   mth=mts(ix)
   scr(1)=za
   scr(2)=awr
   scr(3)=0
   scr(4)=0
   ! mf40: c2 is the izam of the product as on the gendf tape (c2zap,
   ! see sigc), l1 = izap and l2 = lfs (they were 0); one section per
   ! subsection (final state), so the mt is repeated when ns>1
   ! (DLA, IAEA, 30 Nov 2026)
   if (mfcov.eq.40) then
      scr(2)=c2zap(ix)
      scr(3)=mzap(ix)
      scr(4)=mlfs(ix)
   endif
   scr(5)=0
   scr(6)=nmts-ix+1
   if (mfcov.eq.34) then
      mth=mto34
      scr(4)=irelco
      ! mt251 is always the (1,1) block (DLA, IAEA, 1 Dec 2026)
      scr(5)=1
      scr(6)=1
   endif
   call contio(0,nout,0,scr,nb,nw)

   !--loop over second reactions
   do 180 ixp=ix,nmts
   izero=0

   !--check for the trivial derivation case where both ix and ixp
   !--are directly evaluated. if it is, set isd=1.
   isd=0
   if (iabort.ne.1) then
      do k=1,nek
         if (akxy(ix,ix,k).eq.zero) go to 185
         if (akxy(ixp,ixp,k).eq.zero) go to 185
      enddo
      isd=1
  185 continue
   endif

   !--initialize this covariance matrix
   do i=1,ngn
      do j=1,ngn
         cova(i,j)=0
      enddo
   enddo

   nscr1=(11+isd)*imode
   if (isd.ne.1) call repoz(nscr1)

   !--accumulate contributions to this matrix
   !--from all matrices and fine groups on tape.
  200 continue
   if (isd.eq.1) then
     if (ix.ne.ixp) go to 210
   endif
   call contio(nscr1,0,0,scr,nb,nw)
   if (mfh.eq.0) go to 390
   if (mth.eq.0) go to 200
   if (mfcov.eq.34) then
      nmt1h=n1h
   else
      nmt1h=l2h
   endif
   ! mf40: lfs of the scratch section (DLA, IAEA, 30 Nov 2026)
   ! entry of the scratch section (subsection)
   lfsh=0
   if (mfcov.eq.40) lfsh=n1h
   if (isd.ne.1) go to 205
   nmt1d=nmt1h
   nmd=0
   if (mth.eq.mts(ix).and.(mfcov.ne.40.or.lfsh.eq.ix)) go to 205
   ! skip empty covariance matrices for the derived mts
   call tosend(nscr1,0,0,scr)
   go to 200
  205 continue
   mt1lst=1000
   mt1old=mt1lst
   nm=0
   if (mfcov.eq.34) then
      ldlst=-1
      ldold=-1
   endif
  210 continue
   if (isd.eq.1) then
       if (nmd.ge.nmt1d) go to 390
   endif

   !--loop over list records
  220 continue
   call listio(nscr1,0,0,scr,nb,nwds)
   if (mfcov.eq.35) then
      if (ifissp-1.ne.nm) then
         jg=n2h
         go to 380
      endif
   endif
   mat1=l1h
   mt1=l2h
   mta=mt1+1000*mat1
   ! mf40: final state of the second reaction (DLA, IAEA, 30 Nov 2026)
   ! mf40: entry of the second reaction (c1) identifies the matrix
   lfs1=0
   if (mfcov.eq.40) then
      lfs1=nint(c1h)
      mta=lfs1
   endif
   if (mfcov.eq.34) then
      if (mth.eq.0) go to 180
      ld=nint(c1h)
      ld1=nint(c2h)
      ld0=ld*100+ld1
      if (ld0.ne.ldlst) k=1
      if (isd.ne.1) go to 225
      if (ld0.ne.ldlst) nmd=nmd+1
      if (mt1.eq.mts(ixp).and.mat1.eq.mats(ixp)) go to 225
      write(strng,'(''ld='',i3,''  ld1='',i3,''  mt1='',i3)') ld,ld1,mt1
      call error('covout','illegal condition for sad.',strng)
   endif
   if (mta.ne.mt1lst) k=1
   if (isd.ne.1) go to 225
   if (mta.ne.mt1lst) nmd=nmd+1
   if (mt1.eq.mts(ixp).and.mat1.eq.mats(ixp).and.&
     (mfcov.ne.40.or.lfs1.eq.ixp)) go to 225
   ! skip empty covariance matrices for the derived and
   ! non-requested mt1-s
   if (nmd.lt.nmt1d) then
      do while (nb.ne.0)
         call moreio(nscr1,0,0,scr,nb,nwds)
      enddo
      go to 220
   endif

   !--desired mt1 missing.  write empty matrix and abort
   !--speed-up logic for this mt.
   iabort=1
   do while (nb.ne.0)
      call moreio(nscr1,0,0,scr,nb,nwds)
   enddo
   go to 390
  225 continue
   if (mfcov.eq.34) then
      if (ld0.ne.ldlst) nm=nm+1
      ldlst=ld0
   else if (mfcov.ne.35) then
      if (mta.ne.mt1lst) nm=nm+1
   endif
   mt1lst=mta
   nw=n1h
   jg=n2h
   if (nw.eq.1.and.scr(7).eq.zero) go to 380
   ! index first coarse group
   egtjg=un(jg)
   do i=1,ngn
      ig=i
      if (egtjg.ge.egn(i).and.egtjg.lt.egn(i+1)) exit
   enddo
   ! read in rest of data for this group
   ibase=6
   ia=0
   do i=1,nw
      ia=ia+1
      cov(i)=scr(ibase+ia)
      if (nb.gt.0.and.ibase+ia.ge.nwds) then
         call moreio(nscr1,0,0,scr,nb,nwds)
         ibase=0
         ia=0
      endif
   enddo
   if (egtjg.ge.egn(ngn+1)) go to 380
   ! index reactions
   if (mfcov.eq.34) then
      if (ld0.eq.ldold) go to 280
   else
      if (mta.eq.mt1old) go to 280
   endif
   iy=0
   do i=1,nmt
      if (mth.eq.mts(i)) iy=i
   enddo
   iyp=0
   do i=1,nmts
      if (mt1.eq.mts(i).and.mat1.eq.mats(i)) iyp=i
   enddo
   if (mfcov.eq.40) then
      iy=lfsh
      iyp=lfs1
   endif
   if (iy.eq.0.or.iyp.eq.0) call error('covout',&
     'unable to find iy or iyp from mts array.',' ')
   mt1old=mta
   if (mfcov.eq.34) ldold=ld0
   ! index derived energy range for jg
  280 continue
   if (egtjg.ge.ek(k).and.egtjg.lt.ek(k+1)) go to 300
   if (k.eq.nek) go to 380
   k=k+1
   go to 280
  300 continue
   igp=1
   kp=1
   do 310 jgp=1,nw
   if (cov(jgp).eq.zero) go to 310
   egtjgp=un(jgp)
   ! index derived energy range for jgp
  320 continue
   if (egtjgp.ge.ek(kp).and.egtjgp.lt.ek(kp+1)) go to 330
   if (kp.eq.nek) go to 310
   kp=kp+1
   go to 320
   ! index second coarse group
  330 continue
   if (egtjgp.ge.egn(igp).and.egtjgp.lt.egn(igp+1)) go to 350
   if (igp.eq.ngn) go to 310
   igp=igp+1
   go to 330
   ! add this contribution
  350 continue
   if (iyp.eq.iy) then
      cova(igp,ig)=cova(igp,ig)+akxy(iy,ix,k)*akxy(iyp,ixp,kp)*cov(jgp)
      if (cova(igp,ig).ne.zero) izero=1
   else
      cova(igp,ig)=cova(igp,ig)+akxy(iy,ix,k)*akxy(iyp,ixp,kp)*cov(jgp)
      if (cova(igp,ig).ne.zero) izero=1
      cova(ig,igp)=cova(ig,igp)+akxy(iyp,ix,kp)*akxy(iy,ixp,k)*cov(jgp)
      if (cova(ig,igp).ne.zero) izero=1
   endif
  310 continue
   ! close loops over groups and covariance matrices.
  380 continue
   if (jg.lt.nunion) go to 220
   if (mfcov.eq.35) then
      nm=nm+1
      if (nm.eq.ifissp) go to 390
      go to 383
   endif
   if (isd.ne.1) go to 385
   if (izero.eq.0) go to 390
   if (ix.ne.iy.or.ixp.ne.iyp) call error('covout',&
     'unexpectedly, ix ne iy or ixp ne iyp..',' ')
   ! in the trivial derivation case, terminate loops over mt and mt1
  383 continue
   if (nmt1h.gt.1.and.nm.lt.nmt1h) go to 220
   go to  390
  385 continue
   if (mfcov.eq.34) call error('covout','please check isd=1',' ')
   if (nm.lt.nmt1h) go to 220
   go to 200
  390 continue

   ! add contribution from resonance-parameter uncertainty
   if (mfcov.eq.33.and.mf32.ne.0) then
      call rescon(ix,ixp,csig,cova,izero,ngn,nmt1)
   endif

   ! (DLA, IAEA, 1 Dec 2026) checks of the matrix of a reaction with
   ! itself (diagonal block; for mf34 l=l1): correlations |r|>1 and
   ! eigenvalues of the correlation matrix R of the groups with a
   ! positive variance.  An eigenvalue below -epsreg*largest makes the
   ! matrix invalid (not positive semi-definite, evaluation issue).
   ! The checks are done on the evaluated values, before the optional
   ! regularization (ireg=1): R'=(R+delta*I)/(1+delta),
   ! delta=-lowest+epsreg*largest, so that the lowest eigenvalue of R'
   ! is epsreg*largest/(1+delta) > 0; the variances are not changed
   ! and the correlations are divided by 1+delta.  With ireg=1 the
   ! negative variances are first taken in absolute value (listed) and
   ! the eigenvalues of all the groups with a variance > 0 are used for
   ! delta.  Groups with zero variance are left as they are.  Not done
   ! for mfcov=35 (the zero-sum rule of mf35 would be broken).
   ! modified (DLA, IAEA, 8 Dec 2026): the regularization is done here
   ! only for mfcov=34 (ireg=1 shift, ireg=2 nearest correlation
   ! matrix); for mfcov=31, 33, 40 on the joint matrix in jntcov.
   ncorr1=0
   nnege=0
   nposv=0
   ierg=0
   eigmn0=0
   eigmx0=0
   eigmx1=0
   dreg=0
   usencm=.false.
   nitc=0
   ierc=0
   distc=0
   dcmxc=0
   dshc=0
   nabsv=0
   igab1=0
   igab2=0
   diagb=(ix.eq.ixp)
   if (mfcov.eq.34) diagb=(ix.eq.ixp.and.ld.eq.ld1)
   if (diagb) then
      do i1c=1,ngn
         do i2c=i1c+1,ngn
            if (cova(i1c,i1c).gt.zero.and.cova(i2c,i2c).gt.zero) then
               rc=cova(i2c,i1c)/sqrt(cova(i1c,i1c)*cova(i2c,i2c))
               if (abs(rc).gt.1.000001_kr) ncorr1=ncorr1+1
            endif
         enddo
      enddo
      allocate(ipv(ngn))
      do i1c=1,ngn
         if (cova(i1c,i1c).gt.zero) then
            nposv=nposv+1
            ipv(nposv)=i1c
         endif
      enddo
      if (nposv.gt.0) then
         allocate(rcor(nposv,nposv),weig(nposv))
         do i1c=1,nposv
            do i2c=1,nposv
               rcor(i1c,i2c)=cova(ipv(i2c),ipv(i1c))/&
                 sqrt(cova(ipv(i1c),ipv(i1c))*cova(ipv(i2c),ipv(i2c)))
            enddo
         enddo
         call eigsym(nposv,rcor,weig,ierg)
         do neig=1,nposv
            if (weig(neig).lt.-epsreg*weig(nposv)) nnege=nnege+1
         enddo
         eigmn0=weig(1)
         eigmx0=weig(nposv)
         deallocate(rcor,weig)
      endif
      ! ireg=1: negative variances taken in absolute value, then the
      ! eigenvalues of the correlation matrix of all the groups with a
      ! variance > 0 are computed again and the matrix is regularized
      ! if needed, so that a valid matrix is given (DLA, IAEA, 1 Dec 2026)
      ! modified (DLA, IAEA, 8 Dec 2026): here only for mfcov=34 (one
      ! reaction; mfcov=31, 33, 40: joint matrix in jntcov); ireg=1
      ! shift, ireg=2 nearest correlation matrix
      if (ireg.ge.1.and.mfcov.eq.34) then
         do i1c=1,ngn
            if (cova(i1c,i1c).lt.zero) then
               cova(i1c,i1c)=-cova(i1c,i1c)
               nabsv=nabsv+1
               if (igab1.eq.0) igab1=i1c
               igab2=i1c
            endif
         enddo
         if (nabsv.gt.0) then
            nposv1=0
            do i1c=1,ngn
               if (cova(i1c,i1c).gt.zero) then
                  nposv1=nposv1+1
                  ipv(nposv1)=i1c
               endif
            enddo
         else
            nposv1=nposv
         endif
         if (mfcov.eq.34.and.nlab34.gt.0.and.ncm34) then
            ! ireg=2, legord>1: the correlations of the (1,1) block of
            ! the nearest correlation matrix of the joint matrix
            ! (cov34j, DLA, IAEA, 8 Dec 2026)
            usencm=.true.
            do i1c=1,nposv1
               do i2c=1,nposv1
                  if (i1c.ne.i2c) cova(ipv(i2c),ipv(i1c))=&
                    rg34(ipv(i2c),ipv(i1c))*&
                    sqrt(cova(ipv(i1c),ipv(i1c))*cova(ipv(i2c),ipv(i2c)))
               enddo
            enddo
         else if (mfcov.eq.34.and.nlab34.gt.0) then
            ! legord>1: the delta of the joint matrix (cov34j), so that
            ! mt251 is its (1,1) block (DLA, IAEA, 1 Dec 2026)
            if (dreg34.gt.zero) then
               dreg=dreg34
               eigmx1=eigmx0
               do i1c=1,nposv1
                  do i2c=1,nposv1
                     if (i1c.ne.i2c) cova(ipv(i2c),ipv(i1c))=&
                       cova(ipv(i2c),ipv(i1c))/(one+dreg)
                  enddo
               enddo
            endif
         else if (nposv1.gt.0.and.(nnege.gt.0.or.nabsv.gt.0)) then
            allocate(rcor(nposv1,nposv1),weig(nposv1))
            do i1c=1,nposv1
               do i2c=1,nposv1
                  rcor(i1c,i2c)=cova(ipv(i2c),ipv(i1c))/&
                    sqrt(cova(ipv(i1c),ipv(i1c))*cova(ipv(i2c),ipv(i2c)))
               enddo
            enddo
            ! ireg=2: copy, |r|>1 clipped (DLA, IAEA, 8 Dec 2026)
            if (ireg.eq.2.and.nposv1.gt.njncm) then
               write(strng,'(''mt'',i4,'':'',i6,'' groups with variance>0'')')&
                 mth,nposv1
               call mess('covout',strng,'ireg=2 too large: ireg=1 (shift) used')
            else if (ireg.eq.2) then
               allocate(rncm(nposv1,nposv1))
               do i1c=1,nposv1
                  do i2c=1,nposv1
                     rncm(i1c,i2c)=max(-one,min(one,rcor(i1c,i2c)))
                  enddo
               enddo
            endif
            call eigsym(nposv1,rcor,weig,ierg1)
            if (weig(1).lt.-epsreg*weig(nposv1).and.allocated(rncm)) then
               ! nearest correlation matrix (DLA, IAEA, 8 Dec 2026)
               usencm=.true.
               eigmx1=weig(nposv1)
               call ncmcor(nposv1,rncm,etancm,ncmtol,&
                 ncmit,nitc,distc,dcmxc,dshc,ierc,nsyse)
               do i1c=1,nposv1
                  do i2c=1,nposv1
                     if (i1c.ne.i2c) cova(ipv(i2c),ipv(i1c))=&
                       rncm(i2c,i1c)*sqrt(cova(ipv(i1c),ipv(i1c))*&
                       cova(ipv(i2c),ipv(i2c)))
                  enddo
               enddo
            else if (weig(1).lt.-epsreg*weig(nposv1)) then
               dreg=-weig(1)+epsreg*weig(nposv1)
               eigmx1=weig(nposv1)
               do i1c=1,nposv1
                  do i2c=1,nposv1
                     if (i1c.ne.i2c) cova(ipv(i2c),ipv(i1c))=&
                       cova(ipv(i2c),ipv(i1c))/(one+dreg)
                  enddo
               enddo
            endif
            if (allocated(rncm)) deallocate(rncm)
            deallocate(rcor,weig)
         endif
      endif
      deallocate(ipv)
   endif

   !--write out covariance matrix elements for this
   !--range of coarse groups.
   math=matd
   mfh=mfcov
   if (mfh.eq.31) mfh=33
   mth=mts(ix)
   scr(1)=0
   scr(2)=0
   ! mf40: c2 is the izam of the second reaction's product as on the
   ! gendf tape (0 for an mf3 cross section): it identifies the product
   ! when several sections of one mt have the same lfs (mt5)
   ! (DLA, IAEA, 30 Nov 2026)
   if (mfcov.eq.40) scr(2)=c2zap(ixp)
   scr(3)=mats(ixp)
   scr(4)=mts(ixp)
   scr(5)=0
   scr(6)=ngn
   if (mfcov.eq.34) then
      mth=mto34
      scr(3)=mth
      scr(4)=ld
      scr(5)=ld1
   endif
   nwds=6
   call contio(0,nout,0,scr,nb,nwds)
   call timer(time)
   if (mats(ixp).ne.0) then
      if (irelco.eq.0) write(nsyso,'(/&
        &'' absolute covariance ( mt'',i3,'' , ig , mat'',i4,&
        &''/mt'',i3,'' , igp )'',11x,f9.1,''s''/)') mth,mats(ixp),mts(ixp),time
      if (irelco.eq.1) write(nsyso,'(/&
        &'' relative covariance ( mt'',i3,'' , ig , mat'',i4,&
        &''/mt'',i3,'' , igp )'',11x,f9.1,''s''/)') mth,mats(ixp),mts(ixp),time
   else
      if (mfcov.eq.31.or.mfcov.eq.33.or.mfcov.eq.35.or.mfcov.eq.40) then
         if (irelco.eq.0) write(nsyso,'(/&
           &'' absolute covariance ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'',19x,f9.1,''s''/)') mth,mts(ixp),time
         if (irelco.eq.1) write(nsyso,'(/&
           &'' relative covariance ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'',19x,f9.1,''s''/)') mth,mts(ixp),time
         ! (DLA, IAEA, 30 Nov 2026)
         if (mfcov.eq.40) write(nsyso,'('' mt'',i4,'' izap'',i7,&
           &'' lfs'',i3,''  with  mt1'',i4,'' izap'',i7,'' lfs1'',i3/)')&
           mth,mzap(ix),mlfs(ix),mts(ixp),mzap(ixp),mlfs(ixp)
      else if (mfcov.eq.34) then
         if (irelco.eq.0) write(nsyso,'(&
           &/,'' absolute covariance ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'',19x,f9.1,''s'',&
           &/,''             same as ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'')') mts(ix),mts(ixp),time,mto34,mto34
         if (irelco.eq.1) write(nsyso,'(&
           &/,'' relative covariance ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'',19x,f9.1,''s'',&
           &/,''             same as ( mt'',i3,'' , ig , mt'',i3,&
           &'' , igp )'')') mts(ix),mts(ixp),time,mto34,mto34
      endif
   endif
   if (mfcov.eq.34) write(nsyso,'('' for legendre component: '',i2,&
     &'' and '',i2)') ld,ld1
   if (iprint.ne.0) then
      if (izero.eq.1) write(nsyso,'(&
        &''  ig   igp         +0         +1         +2''/&
        &'' ---   ---       ----       ----       ----'')')
      if (izero.eq.0) write(nsyso,'('' zero'')')
   endif
   if (mfcov.eq.34) then
      call alsigc(ngn,nmt1,nunion,alsig,clflx,scr,un,flx,sig,alp,ld,ld1,mtd,mt1)
      mth=mto34
   endif
   nsmall=0
   nnegv=0
   ignv1=0
   ignv2=0
   vnegm=0
   ! (DLA, IAEA, 1 Dec 2026) elements written on the tape: |value|>eps;
   ! for mf35 absolute covariances (1/eV**2, covariance of the spectrum
   ! density, as in the lanl code) most values at low and high outgoing
   ! energies are below 1e-20 and were lost (35 % of the elements for
   ! the 30-group Pu-239 test); 1e-38 (single-precision range) there.
   epsd=eps
   if (mfcov.eq.35.and.irelco.eq.0) epsd=1.e-38_kr
   igsm1=0
   igsm2=0
   do ig=1,ngn
      ig2lo=0
      ng2=0
      ip=0
      ibase=6
      do igp=1,ngn
         ip=ip+1
         ! calculate absolute covariances
         if (mfcov.eq.34) then
            ! groups below the threshold (mt51): zero weight
            ! (DLA, IAEA, 1 Dec 2026)
            if (clflx(ig,1)*clflx(igp,2).ne.zero) then
               scr(ibase+ip)=cova(igp,ig)/(clflx(ig,1)*clflx(igp,2))
            else
               scr(ibase+ip)=0
            endif
         else if (mfcov.eq.35) then
            ! mf35: density averaged over the user groups with the union
            ! group widths (covcal), same quantity as before (DLA, IAEA,
            ! 7 Dec 2026)
            scr(ibase+ip)=cova(igp,ig)/&
              ((egn(ig+1)-egn(ig))*(egn(igp+1)-egn(igp)))
         else
            scr(ibase+ip)=cova(igp,ig)/(cflx(ig)*cflx(igp))
         endif
         if (scr(ibase+ip).ne.zero.and.irelco.ne.0) then
            ! calculate relative covariances
            if (mfcov.eq.34) then
               denom=xmu(igp)*xmu(ig)
            else
               denom=csig(ig,ix)*csig(igp,ixp)
            endif
            if (mfcov.eq.35) then
               ! modified (DLA, IAEA, 1 Dec 2026): divided by chi*chi;
               ! max(chi*chi,1e-20) reduced the relative covariances of
               ! the groups with chi < 1e-10 (low outgoing energies) by
               ! chi*chi/1e-20 (as for mf33, see below)
               if (denom.gt.zero) then
                  scr(ibase+ip)=scr(ibase+ip)/denom*&
                    (egn(ig+1)-egn(ig))*(egn(igp+1)-egn(igp))
                  if (ig.eq.igp.and.denom.lt.eps.and.&
                    scr(ibase+ip).gt.one) then
                     nsmall=nsmall+1
                     if (igsm1.eq.0) igsm1=ig
                     igsm2=ig
                  endif
               else
                  scr(ibase+ip)=0
               endif
            else if (mfcov.eq.34) then
               ! modified (DLA, IAEA, 30 Nov 2026): mu-bar can be
               ! negative; keep the relative covariances of groups with
               ! mu-bar of opposite sign (the lanl code set them to 0)
               if (abs(denom).gt.tiny34) then
                  scr(ibase+ip)=scr(ibase+ip)/denom
               else
                  scr(ibase+ip)=0
               endif
            else
               ! modified (DLA, IAEA, 30 Nov 2026): divided by
               ! sigma*sigma; it was divided by max(sigma*sigma,1e-20),
               ! which reduced the relative covariance of the groups with
               ! sigma < 1e-10 b by sigma*sigma/1e-20.  Diagonal values
               ! above 1 in such groups are counted for a message.
               if (denom.gt.zero) then
                  scr(ibase+ip)=scr(ibase+ip)/denom
                  if (ig.eq.igp.and.ix.eq.ixp.and.denom.lt.eps.and.&
                    scr(ibase+ip).gt.one) then
                     nsmall=nsmall+1
                     if (igsm1.eq.0) igsm1=ig
                     igsm2=ig
                  endif
               else
                  scr(ibase+ip)=0
               endif
            endif
         endif
         ! modified (DLA, IAEA, 1 Dec 2026): a negative variance of the
         ! diagonal block (same reaction) is an evaluation issue; it is
         ! counted and reported (message below), not changed.  The
         ! reset to 5e-7 (DLA, IAEA, 12 Oct 2026, mfcov=33 only) made
         ! up a value and left the matrix invalid (off-diagonal terms,
         ! correlations > 1); no regularization is done in errorr.
         if (diagb.and.ig.eq.igp.and.scr(ibase+ip).lt.zero) then
            nnegv=nnegv+1
            if (ignv1.eq.0) ignv1=ig
            ignv2=ig
            if (scr(ibase+ip).lt.vnegm) vnegm=scr(ibase+ip)
         endif
         if (abs(scr(ibase+ip)).le.epsd) then
            if (ig2lo.eq.0) ip=ip-1
         else
            if (ig2lo.eq.0) ig2lo=igp
            ng2=igp
         endif
      enddo
      if (ng2.ne.0.or.ig.ge.ngn) then
         if (ng2.eq.0) ig2lo=ig
         if (ng2.eq.0) ng2=ig
         scr(1)=0
         scr(2)=0
         scr(3)=ng2-ig2lo+1
         scr(4)=ig2lo
         scr(5)=ng2-ig2lo+1
         scr(6)=ig
         ip=ng2-ig2lo+1
         istart=1
         if (mfcov.eq.34) mfh=mfcov
         call listio(0,nout,0,scr(istart),nb,nw)
         do while (nb.ne.0)
            istart=istart+nw
            call moreio(0,nout,0,scr(istart),nb,nw)
         enddo
         if (izero.ne.0.and.iprint.ne.0) then
            ibase=6
            nw=ip
            do while (nw.gt.0)
               nc=nw
               if (nc.gt.6) nc=6
               write(nsyso,'(i4,i6,1p,6e11.3)')&
                 ig,ig2lo,(scr(ibase+i),i=1,nc)
               ibase=ibase+nc
               ig2lo=ig2lo+nc
               nw=nw-nc
            enddo
         endif
      endif
   enddo
   ! added (DLA, IAEA, 30 Nov 2026)
   ! (DLA, IAEA, 1 Dec 2026) invalid covariance matrix of a reaction:
   ! negative variances, correlations |r|>1 and negative eigenvalues
   ! (evaluation issue, checks done before writing, see above),
   ! reported on nsyso and nsyse; values not changed unless ireg=1, 2
   if (diagb.and.(nposv.gt.0.or.nabsv.gt.0)) then
      write(nsyso,'(/'' eigenvalues of the correlation matrix (user'',&
        &'' groups) of mt'',&
        &i4,'' ('',i4,'' groups with variance>0): min'',1p,e11.3,&
        &'', max'',e11.3,'', negative'',i4)') mth,nposv,eigmn0,&
        eigmx0,nnege
      if (ierg.ne.0) write(nsyso,'('' (eigenvalue iterations not'',&
        &'' converged)'')')
      if (nabsv.gt.0) write(nsyso,'('' ireg='',i1,'':'',i4,&
        &'' negative variances (groups'',i4,''-'',i4,'') taken in'',&
        &'' absolute value'')') ireg,nabsv,igab1,igab2
      if (usencm.and.nlab34.gt.0) then
         ! (DLA, IAEA, 8 Dec 2026)
         write(nsyso,'('' regularized (ireg=2): correlations of the'',&
           &'' nearest correlation matrix of the joint matrix of mt'',&
           &i3)') mtl34
      else if (usencm) then
         write(nsyso,'('' regularized (ireg=2, nearest correlation'',&
           &'' matrix):'',i6,'' iterations, distance'',1p,e10.3,&
           &'', largest change of a correlation'',e10.3,&
           &'', final shift'',e10.3)') nitc,distc,dcmxc,dshc
      else if (dreg.gt.zero.and.mfcov.eq.34.and.nlab34.gt.0) then
         write(nsyso,'('' regularized (ireg=1) with the delta of the'',&
           &'' joint matrix of mt'',i3,'': delta='',1p,e10.3,&
           &'', correlations divided by'',0p,f8.4)') mtl34,dreg,one+dreg
      else if (dreg.gt.zero) then
         write(nsyso,'('' regularized (ireg=1):'',&
        &'' delta='',1p,e10.3,'', correlations divided by'',0p,f8.4,&
        &'', lowest eigenvalue now'',1p,e10.3)') dreg,one+dreg,&
        epsreg*eigmx1/(one+dreg)
      endif
   endif
   if (nnegv.gt.0.or.ncorr1.gt.0.or.nnege.gt.0.or.nabsv.gt.0) then
      if (nabsv.gt.0) then
         write(strng,'(''mt'',i4,'':'',i4,'' negative variances (groups'',&
           &i4,''-'',i4,'')'')') mth,nabsv,igab1,igab2
         write(strng2,'(''abs value (ireg='',i1,'');'',i6,'' |r|>1;'',&
           &i5,'' neg. eigenvalues'')') ireg,ncorr1,nnege
      else if (nnegv.gt.0) then
         write(strng,'(''mt'',i4,'':'',i4,'' negative variances (groups'',&
           &i4,''-'',i4,'')'')') mth,nnegv,ignv1,ignv2
         write(strng2,'(''min '',1p,e10.3,''; '',i6,'' |r|>1;'',i5,&
           &'' negative eigenvalues'')') vnegm,ncorr1,nnege
      else
         write(strng,'(''mt'',i4,'':'',i6,'' correlations |r|>1'')')&
           mth,ncorr1
         write(strng2,'(i5,'' negative eigenvalues (group correlation'',&
           &'' matrix)'')') nnege
      endif
      call mess('covout',strng,strng2)
      if (dreg.gt.zero) then
         write(strng2,'(''correlations divided by'',f8.4,'' (ireg=1)'')')&
           one+dreg
         call mess('covout','invalid covariance matrix (evaluation issue),',&
           strng2)
      else if (usencm) then
         ! (DLA, IAEA, 8 Dec 2026)
         call mess('covout','invalid covariance matrix (evaluation issue),',&
           'nearest correlation matrix (ireg=2)')
         ! not converged: shift as ireg=1 on the last iterate (DLA, IAEA,
         ! 9 Dec 2026)
         if (ierc.eq.1) then
            write(strng,'(''ireg=2 not converged in'',i4,'' it., shift'',&
              &1p,e10.3)') ncmit,dshc
            call mess('covout',strng,&
              'ireg=1 on the last iterate: use with caution')
         endif
      else if (ireg.ge.1.and.mfcov.ne.34) then
         write(strng2,'(''joint regularization below (ireg='',i1,'')'')')&
           ireg
         call mess('covout','invalid covariance matrix (evaluation issue),',&
           strng2)
      else
         call mess('covout','invalid covariance matrix (evaluation issue),',&
           'values not changed')
      endif
   endif
   if (nsmall.gt.0) then
      if (mfcov.eq.40) then
         write(strng,'(''mt'',i4,'' lfs'',i3,'':'',i4,'' groups ('',i4,&
           &''-'',i4,'') sigma<1e-10 b, sd>100%'')')&
           mth,mlfs(ix),nsmall,igsm1,igsm2
      else if (mfcov.eq.35) then
         write(strng,'(''mt'',i4,'':'',i4,'' groups ('',i4,''-'',i4,&
           &'') chi<1e-10, sd>100%'')') mth,nsmall,igsm1,igsm2
      else
         write(strng,'(''mt'',i4,'':'',i4,'' groups ('',i4,''-'',i4,&
           &'') sigma<1e-10 b, sd>100%'')') mth,nsmall,igsm1,igsm2
      endif
      if (mfcov.eq.35) then
         call mess('covout',strng,&
           'negligible spectrum; absolute covariances (irelco=0) advised')
      else
         call mess('covout',strng,&
           'negligible cross sections; absolute covariances (irelco=0) advised')
      endif
   endif

   !--write out diagonal covariance matrix elements of resonance
   !--parameters.
   if (mfcov.eq.33.and.mf32.ne.0) then
      itp=0
      irpc=0
      iupc=0
      ! 1 is tt
      ! 2 is ee, 3 is eg, 4 is ef
      ! 5 is ff, 6 is fg
      ! 7 is gg
      if (mth.eq.18) then
         if (mts(ixp).eq.18) then
            itp=1
            irpc=5
            iupc=5
         else if (mts(ixp).eq.102) then
            itp=1
            irpc=6
            iupc=6
         endif
      else if (mth.eq.102.and.mts(ixp).eq.102) then
         itp=1
         irpc=7
         iupc=7
      else if (mth.eq.2) then
         if (mts(ixp).eq.2) then
            itp=1
            irpc=2
            iupc=2
         else if (mts(ixp).eq.18) then
            itp=1
            irpc=4
         else if (mts(ixp).eq.102) then
            itp=1
            irpc=3
         endif
      else if (mth.eq.1.and.mts(ixp).eq.1) then
         itp=1
         irpc=1
         iupc=1
     endif
     if (itp.eq.0) go to 590
     do ig1=1,ngn
         ig2=ngn*(ig1-1)-(ig1-1)*(ig1-2)/2+1
         if (irpc.eq.1.and.ctt(ig2).gt.zero) go to 510
         if (irpc.eq.2.and.cee(ig2).gt.zero) go to 510
         if (irpc.eq.3.and.ceg(ig2).gt.zero) go to 510
         if (irpc.eq.4.and.cef(ig2).gt.zero) go to 510
         if (irpc.eq.5.and.cff(ig2).gt.zero) go to 510
         if (irpc.eq.6.and.cfg(ig2).gt.zero) go to 510
         if (irpc.eq.7.and.cgg(ig2).gt.zero) go to 510
         if (iupc.eq.1.and.utt(ig2).gt.zero) go to 510
         if (irpc.eq.2.and.uee(ig2).gt.zero) go to 510
         if (iupc.eq.3.and.ueg(ig2).gt.zero) go to 510
         if (iupc.eq.4.and.uef(ig2).gt.zero) go to 510
         if (iupc.eq.5.and.uff(ig2).gt.zero) go to 510
         if (iupc.eq.6.and.ufg(ig2).gt.zero) go to 510
         if (iupc.eq.7.and.ugg(ig2).gt.zero) go to 510
      enddo
      go to 590
  510 continue
      if (ifresr.gt.0.and.(ifunrs.gt.0.and.iupc.gt.0)) then
         write(nsyso,'(&
           &/,5x,''...contribution from resonance parameters (mf=32)...''&
           & ,/,5x,''  ig   igp   resolved  unresolve''&
           & ,/,5x,'' ---   ---   --------  ---------'')')
      else if (ifresr.gt.0) then
         write(nsyso,'(&
           &/,5x,''...contribution from resonance parameters (mf=32)...''&
           & ,/,5x,''  ig   igp   resolved''&
           & ,/,5x,'' ---   ---   --------'')')
      else if (ifunrs.gt.0.and.iupc.gt.0) then
         write(nsyso,'(&
           &/,5x,''...contribution from resonance parameters (mf=32)...''&
           & ,/,5x,''  ig   igp  unresolve''&
           & ,/,5x,'' ---   ---  ---------'')')
      endif
      iscr=1
      jscr=iscr+ngn
      do i=1,ngn
         scr(iscr+i-1)=0
         scr(jscr+i-1)=0
      enddo
      do ig=ig1,ngn
         ig2=ngn*(ig-1)-(ig-1)*(ig-2)/2+1
         if (irpc.eq.1) scr(iscr+ig-1)=ctt(ig2)/cflx(ig)**2
         if (irpc.eq.2) scr(iscr+ig-1)=cee(ig2)/cflx(ig)**2
         if (irpc.eq.3) scr(iscr+ig-1)=ceg(ig2)/cflx(ig)**2
         if (irpc.eq.4) scr(iscr+ig-1)=cef(ig2)/cflx(ig)**2
         if (irpc.eq.5) scr(iscr+ig-1)=cff(ig2)/cflx(ig)**2
         if (irpc.eq.6) scr(iscr+ig-1)=cfg(ig2)/cflx(ig)**2
         if (irpc.eq.7) scr(iscr+ig-1)=cgg(ig2)/cflx(ig)**2
      enddo
      if (ifunrs.gt.0.and.iupc.gt.0) then
         do ig=ig1,ngn
            ig2=ngn*(ig-1)-(ig-1)*(ig-2)/2+1
            if (iupc.eq.1) scr(jscr+ig-1)=utt(ig2)/cflx(ig)**2
            if (iupc.eq.2) scr(jscr+ig-1)=uee(ig2)/cflx(ig)**2
            if (iupc.eq.3) scr(jscr+ig-1)=ueg(ig2)/cflx(ig)**2
            if (iupc.eq.4) scr(jscr+ig-1)=uef(ig2)/cflx(ig)**2
            if (iupc.eq.5) scr(jscr+ig-1)=uff(ig2)/cflx(ig)**2
            if (iupc.eq.6) scr(jscr+ig-1)=ufg(ig2)/cflx(ig)**2
            if (iupc.eq.7) scr(jscr+ig-1)=ugg(ig2)/cflx(ig)**2
         enddo
      endif
     if (irelco.eq.1) then
         do ig=ig1,ngn
            scr(iscr+ig-1)=scr(iscr+ig-1)/(csig(ig,ix)*csig(ig,ixp))
         enddo
         if (ifunrs.gt.0.and.iupc.gt.0) then
            do ig=ig1,ngn
               scr(jscr+ig-1)=scr(jscr+ig-1)/(csig(ig,ix)*csig(ig,ixp))
            enddo
         endif
      endif
      if (ifresr.gt.0.and.(ifunrs.gt.0.and.iupc.gt.0)) then
         do ig=ig1,ngn
            if (scr(iscr+ig-1).gt.zero.or.scr(jscr+ig-1).gt.zero) then
               write(nsyso,'(5x,i4,i6,1p,6e11.3)')&
                 ig,ig,scr(iscr+ig-1),scr(jscr+ig-1)
            endif
         enddo
      else if (ifresr.gt.0) then
         do ig=ig1,ngn
            if (scr(iscr+ig-1).gt.zero) then
               write(nsyso,'(5x,i4,i6,1p,6e11.3)') ig,ig,scr(iscr+ig-1)
            endif
         enddo
      else if (ifunrs.gt.0.and.iupc.gt.0) then
         do ig=ig1,ngn
            if (scr(jscr+ig-1).gt.0.) then
               write(nsyso,'(5x,i4,i6,1p,6e11.3)')&
                 ig,ig,scr(jscr+ig-1)
            endif
         enddo
      endif
  590 continue
   endif

   !--close loops over reaction types.
   nscr1=11*imode
   mt1lst=1000
  180 continue
   call asend(nout,0)
  170 continue
   ! legord>1: mf34/mtl34 after mf34/mt251 (DLA, IAEA, 1 Dec 2026)
   if (mfcov.eq.34.and.nlab34.gt.0.and.nout.ne.0) call wrt34
   ! il0=2: mf34/mts34 after mtl34 (DLA, IAEA, 3 Dec 2026)
   if (mfcov.eq.34.and.il0.eq.2.and.nout.ne.0) call wrt295

   !--covout is finished.
   call closz(nscr1)
   call closz(nscr2)
   if (mfcov.eq.34) call closz(nscr4)
   if (allocated(scr)) deallocate(scr)
   if (allocated(cff)) deallocate(cff)
   if (allocated(cfg)) deallocate(cfg)
   if (allocated(cgg)) deallocate(cgg)
   if (allocated(cee)) deallocate(cee)
   if (allocated(cef)) deallocate(cef)
   if (allocated(ceg)) deallocate(ceg)
   if (allocated(ctt)) deallocate(ctt)
   if (allocated(ufg)) deallocate(ufg)
   if (allocated(uef)) deallocate(uef)
   if (allocated(ueg)) deallocate(ueg)
   if (allocated(uff)) deallocate(uff)
   if (allocated(ugg)) deallocate(ugg)
   if (allocated(uee)) deallocate(uee)
   if (allocated(utt)) deallocate(utt)
   deallocate(cflx)
   deallocate(cova)
   deallocate(csig)
   deallocate(alp)
   if (allocated(lmt1)) deallocate(lmt1)
   if (allocated(lmt2)) deallocate(lmt2)
   if (allocated(xmu)) deallocate(xmu)
   if (allocated(alsig)) deallocate(alsig)
   if (allocated(clflx)) deallocate(clflx)
   if (allocated(crr)) deallocate(crr)
   ! (DLA, IAEA, 30 Nov 2026)
   if (allocated(amul)) deallocate(amul)
   if (allocated(amulf)) deallocate(amulf)
   if (allocated(wunion)) deallocate(wunion)
   ! legord>1 (DLA, IAEA, 1 Dec 2026)
   if (allocated(clab34)) deallocate(clab34)
   if (allocated(mlab34)) deallocate(mlab34)
   if (allocated(covl34)) deallocate(covl34)
   if (allocated(w34)) deallocate(w34)
   if (allocated(amg34)) deallocate(amg34)
   if (allocated(gbl34)) deallocate(gbl34)
   if (allocated(covz34)) deallocate(covz34)
   if (allocated(gz34)) deallocate(gz34)
   if (nout.eq.0) return
   call afend(nout,0)
   call amend(nout,0)
   return
   end subroutine covout

   subroutine jntcov
   !--------------------------------------------------------------------
   ! Joint check of the covariance matrices of all the reactions of
   ! this material written on nout (mfcov=31, 33, 40; user groups).
   ! (DLA, IAEA, 7 Dec 2026)
   !  - always: for every pair of different reactions the correlations
   !    |r|>1 of their block are counted and listed (evaluation issue:
   !    covout checks only the block of each reaction with itself);
   !  - ireg=1, 2: the joint matrix of the reactions (rows with a
   !    variance>0, at most njmax) is regularized: negative variances
   !    in absolute value, correlations clipped to +-1 and, when the
   !    lowest eigenvalue of the joint correlation matrix R is below
   !    -epsreg*largest, ireg=1: R'=(R+delta*I)/(1+delta), delta=
   !    -lowest+epsreg*largest; ireg=2 (DLA, IAEA, 8 Dec 2026): R' the
   !    nearest correlation matrix with eigenvalues >= etancm (9 Dec
   !    2026; was epsreg*largest) and the zeros of R kept (ncmcor, at most njncm rows, else
   !    ireg=1): the rows of nout cover the non-zero values, so the
   !    regularized values can be written there; variances unchanged;
   !    nout is rewritten.  (ireg=1 was ireg=2 until 8 Dec 2026.)
   ! modified (DLA, IAEA, 8 Dec 2026): derived reactions (mfcov=31, 33).
   ! A reaction is derived in a group when it is a sum of other
   ! reactions there (akxy(i,i,k)=0 in the range k of the group: nc
   ! sub-subsections with lty=0, e.g. mt1 and mt4, or mt1 added by
   ! addmt1).  Its covariance is a linear combination of those of the
   ! independent reactions, so it adds no information: the check and
   ! the regularization use the independent reactions only, and the
   ! blocks of the derived reactions are rebuilt from the regularized
   ! independent ones (C_D = T C_I T^T, C_DI = T C_I), so that they stay
   ! the sums of their parts.  With the derived reactions in the joint
   ! matrix the same defect was counted several times and delta was
   ! over-estimated (ENDF/B-VIII.0 U-235 on the evaluator grid: 442
   ! instead of 297).  The |r|>1 of the blocks of derived reactions are
   ! listed as inherited.  A derived reaction whose covariance on nout
   ! is not the one rebuilt from its parts (given explicitly besides
   ! its nc formula; not found in real files) is reported and left
   ! out of the joint matrix and unchanged.  A user group across a
   ! boundary of the nc energy ranges takes the formula of the range
   ! of its mid-point (message).  A derived reaction with a part that
   ! is not on nout is treated as independent (message).  mfcov=40:
   ! all the reactions are independent.
   ! Blocks with other materials (mat1>0) are not included.  The last
   ! material matd on nout is the one written by this run (nin may
   ! hold an earlier one).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso,nsyse
   use util   ! provides repoz,openz,closz,mess,error,skiprz
   use endf   ! provides endf routines and variables
   use mathm  ! provides eigsym, ncmcor
   ! internals
   integer,parameter::njmax=15000
   integer::mfo,nr,nocc,iocc,nb,nw,nwb,i,ir,jr,ig,igp,k,n,ier,nneg
   integer::nsub,isub,ng2,ig2lo,nwr,loc,npair,npairi,nscr7,nabs,nclip
   integer::ip,iq,ia,ja,kr2,ntot,nder,nexc,nstr,nmis,it
   integer,dimension(:),allocatable::krmt,kakx
   integer,dimension(:,:),allocatable::ncnt,igmx,jgmx,ipos,itot
   real(kr),dimension(:),allocatable::krc2,b,w
   real(kr),dimension(:,:),allocatable::var,rmx,a,sg,ctot
   real(kr),dimension(:),allocatable::dmx
   ! ireg=2: regularized joint correlation matrix (DLA, IAEA, 8 Dec 2026)
   real(kr),dimension(:,:),allocatable::rreg
   logical::usencm
   integer::nit,ierc
   real(kr)::dist,dcmx,wnew,dsh
   real(kr),dimension(:,:,:),allocatable::tco
   logical,dimension(:),allocatable::isder,isexc
   logical,dimension(:,:),allocatable::der
   real(kr)::c2s,si,sj,r,dreg,wmin,wmax,gm,v,cmx
   logical::doreg,rewrite,chg
   character(60)::strng,strng2
   real(kr),parameter::zero=0,one=1
   real(kr),parameter::rtol=1.000001_kr
   real(kr),parameter::ctol=1.e-3_kr

   if (nout.eq.0) return
   mfo=mfcov
   if (mfo.eq.31) mfo=33
   nwb=max(npage+50,ngn+12)
   allocate(b(nwb))

   !--count the materials matd and the reactions of the last one
   call repoz(nout)
   call tpidio(nout,0,0,b,nb,nw)
   nocc=0
   nr=0
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.eq.-1) exit
      if (math.eq.0) cycle
      if (math.ne.matd) then
         call tomend(nout,0,0,b)
         cycle
      endif
      nocc=nocc+1
      nr=0
      ! sections of this occurrence
      do
         if (mfh.eq.mfo.and.mth.gt.0.and.n2h.gt.0) nr=nr+1
         call tosend(nout,0,0,b)
         call contio(nout,0,0,b,nb,nw)
         do while (math.gt.0.and.mth.eq.0)
            call contio(nout,0,0,b,nb,nw)
         enddo
         if (math.le.0) exit
      enddo
   enddo
   if (nocc.eq.0.or.nr.eq.0) then
      deallocate(b)
      return
   endif

   !--keys, self variances and group cross sections (mf3) of the
   !--reactions
   allocate(krmt(nr),krc2(nr),var(ngn,nr),sg(ngn,nr))
   var=0
   sg=0
   ir=0
   call skipm(nocc)
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.mfo.or.n2h.eq.0) then
         call tosend(nout,0,0,b)
         cycle
      endif
      ir=ir+1
      krmt(ir)=mth
      krc2(ir)=0
      if (mfcov.eq.40) krc2(ir)=c2h
      nsub=n2h
      do isub=1,nsub
         call contio(nout,0,0,b,nb,nw)
         c2s=0
         if (mfcov.eq.40) c2s=c2h
         jr=0
         if (l1h.eq.0.and.l2h.eq.mth.and.same(c2s,krc2(ir))) jr=ir
         call rdrow(ig,ig2lo,ng2)
         do
            if (jr.eq.ir.and.ig.ge.ig2lo.and.ig.le.ig2lo+ng2-1)&
              var(ig,ir)=b(6+ig-ig2lo+1)
            if (ig.ge.ngn) exit
            call rdrow(ig,ig2lo,ng2)
         enddo
      enddo
      call tosend(nout,0,0,b)
   enddo
   if (mfcov.ne.40) call rdsig

   !--derived reactions and their coefficients in terms of the
   !--independent ones (group by group, akxy of the range of the group)
   allocate(der(ngn,nr),isder(nr),isexc(nr),kakx(nr))
   der=.false.
   isder=.false.
   isexc=.false.
   kakx=0
   nstr=0
   nmis=0
   if (mfcov.ne.40.and.allocated(akxy)) then
      do ir=1,nr
         do ia=1,size(akxy,1)
            if (mts(ia).eq.krmt(ir).and.mats(ia).eq.0) kakx(ir)=ia
         enddo
      enddo
      allocate(tco(nr,nr,ngn))
      tco=0
      do ig=1,ngn
         gm=(egn(ig)+egn(ig+1))/2
         k=1
         do while (k.lt.nek.and.gm.ge.ek(k+1))
            k=k+1
         enddo
         do ir=1,nr
            tco(ir,ir,ig)=1
            ia=kakx(ir)
            if (ia.eq.0) cycle
            if (akxy(ia,ia,k).ne.zero) cycle
            ! derived in this group: its formula
            der(ig,ir)=.true.
            tco(ir,ir,ig)=0
            do ja=1,size(akxy,1)
               if (akxy(ja,ia,k).eq.zero) cycle
               jr=0
               do kr2=1,nr
                  if (kakx(kr2).eq.ja) jr=kr2
               enddo
               if (jr.eq.0) then
                  ! a part not on nout: not rebuilt
                  der(ig,ir)=.false.
                  exit
               endif
               tco(jr,ir,ig)=tco(jr,ir,ig)+akxy(ja,ia,k)
            enddo
            if (.not.der(ig,ir)) then
               tco(:,ir,ig)=0
               tco(ir,ir,ig)=1
               nmis=nmis+1
            endif
         enddo
         ! parts that are themselves derived: substitute their formulas
         do it=1,nr
            chg=.false.
            do ir=1,nr
               if (.not.der(ig,ir)) cycle
               do jr=1,nr
                  if (jr.eq.ir.or.tco(jr,ir,ig).eq.zero) cycle
                  if (.not.der(ig,jr)) cycle
                  v=tco(jr,ir,ig)
                  tco(jr,ir,ig)=0
                  do kr2=1,nr
                     tco(kr2,ir,ig)=tco(kr2,ir,ig)+v*tco(kr2,jr,ig)
                  enddo
                  chg=.true.
               enddo
            enddo
            if (.not.chg) exit
         enddo
         ! group across a boundary of the nc energy ranges
         do k=1,nek-1
            if (ek(k+1).gt.egn(ig)*(1+1.e-6_kr).and.&
              ek(k+1).lt.egn(ig+1)*(1-1.e-6_kr)) nstr=nstr+1
         enddo
      enddo
      do ir=1,nr
         isder(ir)=any(der(:,ir))
      enddo
   endif
   nder=count(isder)
   if (nstr.gt.0) then
      write(strng,'(i6,'' group/range boundary crossings'')') nstr
      call mess('jntcov',strng,&
        'derived formula of the range of the group mid-point')
   endif
   if (nmis.gt.0) then
      write(strng,'(i6,'' derived rows with a part not on nout'')') nmis
      call mess('jntcov',strng,'taken as independent')
   endif

   !--all the blocks on nout (absolute covariances), rows (ig,ir)
   allocate(itot(ngn,nr))
   ntot=ngn*nr
   doreg=(ireg.ge.1)
   usencm=.false.
   if (doreg.and.nder.gt.0.and.ntot.gt.njmax) then
      write(strng,'(''matrix of'',i7,'' rows > '',i6)') ntot,njmax
      write(strng2,'(''ireg='',i1,'' not done (size)'')') ireg
      call mess('jntcov',strng,strng2)
      doreg=.false.
   endif
   do ir=1,nr
      do ig=1,ngn
         itot(ig,ir)=ig+(ir-1)*ngn
      enddo
   enddo
   if (doreg.and.nder.gt.0) then
      allocate(ctot(ntot,ntot))
      ctot=0
      call rdall
   endif

   !--derived reactions: the covariance on nout must be the one rebuilt
   !--from the independent reactions (else: given explicitly, left out;
   !--checked when ireg=1, 2, the default run is not changed)
   nexc=0
   if (allocated(ctot)) then
      allocate(dmx(nr))
      do ir=1,nr
         if (.not.isder(ir)) cycle
         cmx=0
         v=0
         do ig=1,ngn
            if (.not.der(ig,ir)) cycle
            do jr=1,nr
               do igp=1,ngn
                  r=rebuilt(ig,ir,igp,jr,.false.)
                  cmx=max(cmx,abs(ctot(itot(ig,ir),itot(igp,jr))))
                  v=max(v,abs(r-ctot(itot(ig,ir),itot(igp,jr))))
               enddo
            enddo
         enddo
         dmx(ir)=0
         if (cmx.gt.zero) dmx(ir)=v/cmx
         if (dmx(ir).gt.ctol) then
            isexc(ir)=.true.
            nexc=nexc+1
            write(strng,'(''mt'',i4,'': covariance not the sum of its'',&
              &'' parts'')') krmt(ir)
            write(strng2,'(''largest difference'',1p,e10.3,&
              &'' of the block max; left out'')') dmx(ir)
            call mess('jntcov',strng,strng2)
         endif
      enddo
      deallocate(dmx)
      if (nexc.gt.0) write(nsyso,'(/'' joint check: given explicitly'',&
        &'' besides the nc formula (not rebuilt, not regularized):'',&
        &20i5)') pack(krmt,isexc)
   endif
   if (nder.gt.0) write(nsyso,'(/'' joint check: derived reactions'',&
     &'' (sums of other reactions in some groups, not in the joint'',&
     &'' matrix):'',20i5)') pack(krmt,isder)

   !--positions in the joint matrix (independent rows, variance not 0)
   allocate(ipos(ngn,nr))
   n=0
   nabs=0
   do ir=1,nr
      do ig=1,ngn
         ipos(ig,ir)=0
         if (der(ig,ir).or.isexc(ir)) cycle
         if (var(ig,ir).ne.zero) then
            n=n+1
            ipos(ig,ir)=n
            if (var(ig,ir).lt.zero) nabs=nabs+1
         endif
      enddo
   enddo
   if (doreg.and.(n.eq.0.or.n.gt.njmax)) doreg=.false.
   if (doreg) then
      allocate(a(n,n))
      a=0
      do i=1,n
         a(i,i)=1
      enddo
   endif

   !--correlations of the blocks (and joint matrix for ireg=1, 2)
   allocate(ncnt(nr,nr),igmx(nr,nr),jgmx(nr,nr),rmx(nr,nr))
   ncnt=0
   igmx=0
   jgmx=0
   rmx=0
   nclip=0
   ir=0
   call skipm(nocc)
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.mfo.or.n2h.eq.0) then
         call tosend(nout,0,0,b)
         cycle
      endif
      ir=ir+1
      nsub=n2h
      do isub=1,nsub
         call contio(nout,0,0,b,nb,nw)
         jr=0
         if (l1h.eq.0) then
            c2s=0
            if (mfcov.eq.40) c2s=c2h
            do k=1,nr
               if (krmt(k).eq.l2h.and.same(c2s,krc2(k))) jr=k
            enddo
         endif
         call rdrow(ig,ig2lo,ng2)
         do
            if (jr.gt.0.and.var(ig,ir).ne.zero) then
               si=sqrt(abs(var(ig,ir)))
               do k=1,ng2
                  igp=ig2lo+k-1
                  if (var(igp,jr).eq.zero) cycle
                  if (jr.eq.ir.and.igp.eq.ig) cycle
                  sj=sqrt(abs(var(igp,jr)))
                  r=b(6+k)/(si*sj)
                  if (jr.ne.ir.and.abs(r).gt.rtol) then
                     ncnt(ir,jr)=ncnt(ir,jr)+1
                     if (abs(r).gt.rmx(ir,jr)) then
                        rmx(ir,jr)=abs(r)
                        igmx(ir,jr)=ig
                        jgmx(ir,jr)=igp
                     endif
                  endif
                  ip=ipos(ig,ir)
                  iq=ipos(igp,jr)
                  if (ip.eq.0.or.iq.eq.0) cycle
                  if (abs(r).gt.rtol) nclip=nclip+1
                  if (doreg) then
                     r=max(-one,min(one,r))
                     a(max(ip,iq),min(ip,iq))=r
                  endif
               enddo
            endif
            if (ig.ge.ngn) exit
            call rdrow(ig,ig2lo,ng2)
         enddo
      enddo
      call tosend(nout,0,0,b)
   enddo

   !--list the pairs of reactions with |r|>1 (derived ones: inherited)
   npair=0
   npairi=0
   do ir=1,nr
      do jr=1,nr
         if (ncnt(ir,jr).eq.0) cycle
         npair=npair+1
         if (.not.isder(ir).and..not.isder(jr)) npairi=npairi+1
      enddo
   enddo
   write(nsyso,'(/'' joint check of the covariance matrices (user'',&
     &'' groups, '',i4,'' reactions): pairs of reactions with'',&
     &'' |r|>1:'',i5,'' (independent reactions:'',i5,'')'')')&
     nr,npair,npairi
   do ir=1,nr
      do jr=1,nr
         if (ncnt(ir,jr).eq.0) cycle
         strng2=' '
         if (isder(ir).or.isder(jr)) strng2=' (derived reaction, inherited)'
         if (mfcov.eq.40) then
            write(nsyso,'(''   mt'',i4,'' izam'',f12.3,'' / mt'',i4,&
              &'' izam'',f12.3,'':'',i7,'' |r|>1, max'',1p,e10.3,&
              &'' (groups'',i5,'','',i5,'')'')') krmt(ir),krc2(ir),&
              krmt(jr),krc2(jr),ncnt(ir,jr),rmx(ir,jr),igmx(ir,jr),&
              jgmx(ir,jr)
         else
            write(nsyso,'(''   mt'',i4,'' / mt'',i4,'':'',i7,&
              &'' |r|>1, max'',1p,e10.3,'' (groups'',i5,'','',i5,&
              &'')'',a)') krmt(ir),krmt(jr),ncnt(ir,jr),rmx(ir,jr),&
              igmx(ir,jr),jgmx(ir,jr),trim(strng2)
         endif
      enddo
   enddo
   if (npairi.gt.0) then
      write(strng,'(i5,'' pairs of reactions with |r|>1'',&
        &'' (cross blocks)'')') npairi
      if (ireg.ge.1) then
         write(strng2,'(''invalid joint matrix (evaluation issue),'',&
           &'' ireg='',i1,'' below'')') ireg
         call mess('jntcov',strng,strng2)
      else
         call mess('jntcov',strng,&
           'invalid joint matrix (evaluation issue), values not changed')
      endif
   endif

   !--ireg=1, 2: eigenvalues of the joint correlation matrix; delta
   !--(ireg=1) or nearest correlation matrix (ireg=2)
   if (.not.doreg) then
      if (ireg.ge.1) then
         write(strng,'(''joint matrix of'',i7,'' rows'')') n
         write(strng2,'(''ireg='',i1,'': not regularized (size)'')') ireg
         call mess('jntcov',strng,strng2)
      endif
      go to 900
   endif
   ! ireg=2: copy of the clipped matrix (full, symmetric)
   if (ireg.eq.2.and.n.le.njncm) then
      allocate(rreg(n,n))
      do i=1,n
         do k=1,i
            rreg(i,k)=a(i,k)
            rreg(k,i)=a(i,k)
         enddo
      enddo
   else if (ireg.eq.2) then
      write(strng,'(''joint matrix of'',i7,'' rows >'',i6)') n,njncm
      call mess('jntcov',strng,'ireg=2 too large: ireg=1 (shift) used')
   endif
   allocate(w(n))
   call eigsym(n,a,w,ier)
   deallocate(a)
   wmin=w(1)
   wmax=w(n)
   nneg=0
   do i=1,n
      if (w(i).lt.-epsreg*wmax) nneg=nneg+1
   enddo
   deallocate(w)
   dreg=0
   write(nsyso,'('' ireg='',i1,'': joint matrix of the independent'',&
     &'' reactions,'',i7,'' rows with variance>0:'',i5,'' negative'',&
     &'' variances (absolute value),'',i7,'' correlations |r|>1'',&
     &'' clipped''/&
     &''   eigenvalues of the clipped correlation matrix: min'',1p,&
     &e11.3,'', max'',e11.3,'', below -epsreg*max'',i6)') ireg,n,nabs,&
     nclip,wmin,wmax,nneg
   if (nder.gt.0) write(nsyso,'(''   derived reactions rebuilt from'',&
     &'' the regularized independent ones'')')
   if (ier.ne.0) write(nsyso,'(''   (eigenvalue iterations not'',&
     &'' converged)'')')
   if (nneg.gt.0.and.allocated(rreg)) then
      !--ireg=2: nearest correlation matrix (DLA, IAEA, 8 Dec 2026)
      usencm=.true.
      call ncmcor(n,rreg,etancm,ncmtol,ncmit,nit,dist,dcmx,dsh,ierc,&
        nsyse)
      ! lowest eigenvalue of the result
      allocate(a(n,n),w(n))
      a=rreg
      call eigsym(n,a,w,ier)
      wnew=w(1)
      deallocate(a,w)
      write(nsyso,'(''   regularized (nearest correlation matrix):'',&
        &i6,'' iterations, distance'',1p,e10.3,'' (frobenius),''/&
        &''   largest change of a correlation'',e10.3,&
        &'', lowest eigenvalue now'',e10.3,'', final shift'',e10.3)')&
        nit,dist,dcmx,wnew,dsh
      write(strng,'(''ireg=2: nearest correlation matrix,'',i6,&
        &'' it.'')') nit
      write(strng2,'(''largest change of a correlation'',1p,e10.3)') dcmx
      call mess('jntcov',strng,strng2)
      if (ierc.eq.1) then
         ! not converged: shift as ireg=1 on the last iterate (DLA,
         ! IAEA, 9 Dec 2026)
         write(strng,'(''ireg=2 not converged in'',i4,'' it., shift'',&
           &1p,e10.3)') ncmit,dsh
         call mess('jntcov',strng,&
           'ireg=1 on the last iterate: use with caution')
      else if (ierc.eq.2) then
         call mess('jntcov','ireg=2: eigenvector iterations',&
           'not converged (eigsyv), check the result')
      endif
   else if (nneg.gt.0) then
      dreg=-wmin+epsreg*wmax
      write(nsyso,'(''   regularized: delta='',1p,e10.3,&
        &'', correlations divided by'',0p,f9.4,&
        &'', lowest eigenvalue now'',1p,e10.3)') dreg,one+dreg,&
        epsreg*wmax/(one+dreg)
      write(strng,'(''ireg=1: correlations divided by'',f9.4)') one+dreg
      if (dreg.gt.one) then
         ! more than half of every correlation removed
         call mess('jntcov',strng,&
           'most of the evaluated correlation is removed')
      else
         call mess('jntcov',strng,'joint matrix of all the reactions')
      endif
   endif
   rewrite=(dreg.gt.zero.or.usencm.or.nclip.gt.0.or.nabs.gt.0)
   if (.not.rewrite) go to 900

   !--regularized independent covariances (absolute) in ctot
   if (nder.gt.0) then
      do ir=1,nr
         do ig=1,ngn
            if (ipos(ig,ir).eq.0) cycle
            si=sqrt(abs(var(ig,ir)))
            do jr=1,nr
               do igp=1,ngn
                  if (ipos(igp,jr).eq.0) cycle
                  sj=sqrt(abs(var(igp,jr)))
                  if (jr.eq.ir.and.igp.eq.ig) then
                     ctot(itot(ig,ir),itot(igp,jr))=&
                       abs(ctot(itot(ig,ir),itot(igp,jr)))
                  else
                     r=ctot(itot(ig,ir),itot(igp,jr))/&
                       (absc(ig,ir)*absc(igp,jr))
                     r=max(-one,min(one,r))
                     ctot(itot(ig,ir),itot(igp,jr))=&
                       rnew(ipos(ig,ir),ipos(igp,jr),r)*&
                       absc(ig,ir)*absc(igp,jr)
                  endif
               enddo
            enddo
         enddo
      enddo
   endif

   !--rewrite nout with the regularized values (copy on nscr7, back)
   nscr7=17
   if (nout.lt.0) nscr7=-nscr7
   call openz(nscr7,1)
   call repoz(nout)
   call repoz(nscr7)
   call tpidio(nout,nscr7,0,b,nb,nw)
   iocc=0
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.eq.-1) exit
      if (math.eq.0) then
         call contio(0,nscr7,0,b,nb,nw)
         cycle
      endif
      if (math.eq.matd) iocc=iocc+1
      if (math.ne.matd.or.iocc.lt.nocc) then
         call contio(0,nscr7,0,b,nb,nw)
         call tomend(nout,nscr7,0,b)
         cycle
      endif
      ! the material of this run
      ir=0
      do
         if (math.le.0) then
            call contio(0,nscr7,0,b,nb,nw)
            exit
         endif
         call contio(0,nscr7,0,b,nb,nw)
         if (mth.ne.0.and.(mfh.ne.mfo.or.n2h.eq.0)) then
            call tosend(nout,nscr7,0,b)
         else if (mth.ne.0) then
            ir=ir+1
            nsub=n2h
            do isub=1,nsub
               call contio(nout,nscr7,0,b,nb,nw)
               jr=0
               if (l1h.eq.0) then
                  c2s=0
                  if (mfcov.eq.40) c2s=c2h
                  do k=1,nr
                     if (krmt(k).eq.l2h.and.same(c2s,krc2(k))) jr=k
                  enddo
               endif
               call rdrow(ig,ig2lo,ng2)
               do
                  if (jr.gt.0) call newrow(ig,ir,ig2lo,ng2,jr)
                  call wrrow
                  if (ig.ge.ngn) exit
                  call rdrow(ig,ig2lo,ng2)
               enddo
            enddo
            call tosend(nout,nscr7,0,b)
         endif
         call contio(nout,0,0,b,nb,nw)
      enddo
   enddo
   call atend(nscr7,0)
   ! copy back to nout
   call repoz(nout)
   call repoz(nscr7)
   call tpidio(nscr7,nout,0,b,nb,nw)
   call contio(nscr7,nout,0,b,nb,nw)
   do
      if (math.ne.0) call tomend(nscr7,nout,0,b)
      call contio(nscr7,0,0,b,nb,nw)
      if (math.eq.-1) exit
      call contio(0,nout,0,b,nb,nw)
   enddo
   call atend(nout,0)
   call closz(nscr7)

  900 continue
   deallocate(b,krmt,krc2,var,sg,ipos,ncnt,igmx,jgmx,rmx,itot)
   deallocate(der,isder,isexc,kakx)
   if (allocated(a)) deallocate(a)
   if (allocated(ctot)) deallocate(ctot)
   if (allocated(tco)) deallocate(tco)
   if (allocated(rreg)) deallocate(rreg)
   return

   contains

   real(kr) function rnew(ip1,iq1,r1)
   ! regularized correlation of the joint rows ip1, iq1 (clipped value
   ! r1): ireg=1 r1/(1+delta), ireg=2 the nearest correlation matrix
   ! (DLA, IAEA, 8 Dec 2026)
   integer::ip1,iq1
   real(kr)::r1
   if (usencm) then
      rnew=rreg(ip1,iq1)
   else
      rnew=r1/(one+dreg)
   endif
   end function rnew

   logical function same(x,y)
   ! equal c2 values (izam zzzaaa.sss) within the 7-digit precision
   real(kr)::x,y
   same=(abs(x-y).le.1.e-6_kr*max(abs(x),abs(y),one))
   end function same

   real(kr) function absc(ig1,ir1)
   ! standard deviation (absolute) of row (ig1,ir1), from its variance
   integer::ig1,ir1
   absc=sqrt(abs(var(ig1,ir1)))
   if (irelco.ne.0) absc=absc*abs(sg(ig1,ir1))
   end function absc

   real(kr) function rebuilt(ig1,ir1,ig2,ir2,rel)
   ! covariance of rows (ig1,ir1),(ig2,ir2) rebuilt from the independent
   ! reactions in ctot (absolute; relative when rel and irelco=1)
   integer::ig1,ir1,ig2,ir2
   logical::rel
   integer::j1,j2
   real(kr)::t1,t2,s
   s=0
   do j1=1,nr
      t1=tco(j1,ir1,ig1)
      if (t1.eq.zero) cycle
      do j2=1,nr
         t2=tco(j2,ir2,ig2)
         if (t2.eq.zero) cycle
         s=s+t1*t2*ctot(itot(ig1,j1),itot(ig2,j2))
      enddo
   enddo
   if (rel.and.irelco.ne.0) then
      if (sg(ig1,ir1).ne.zero.and.sg(ig2,ir2).ne.zero) then
         s=s/(sg(ig1,ir1)*sg(ig2,ir2))
      else
         s=0
      endif
   endif
   rebuilt=s
   end function rebuilt

   subroutine newrow(ig1,ir1,ilo,nval,jr1)
   ! regularized values of one row of block (ir1,jr1) in b
   integer::ig1,ir1,ilo,nval,jr1
   integer::kk,ig2
   real(kr)::s1,s2,rr
   do kk=1,nval
      ig2=ilo+kk-1
      if (isexc(ir1).or.isexc(jr1)) cycle
      if (nder.gt.0.and.(der(ig1,ir1).or.der(ig2,jr1))) then
         ! a derived row: rebuilt from the regularized independent ones
         b(6+kk)=rebuilt(ig1,ir1,ig2,jr1,.true.)
         cycle
      endif
      if (var(ig1,ir1).eq.zero.or.var(ig2,jr1).eq.zero) cycle
      s1=sqrt(abs(var(ig1,ir1)))
      s2=sqrt(abs(var(ig2,jr1)))
      if (jr1.eq.ir1.and.ig2.eq.ig1) then
         b(6+kk)=abs(b(6+kk))
      else
         rr=b(6+kk)/(s1*s2)
         rr=max(-one,min(one,rr))
         b(6+kk)=rnew(ipos(ig1,ir1),ipos(ig2,jr1),rr)*s1*s2
      endif
   enddo
   end subroutine newrow

   subroutine rdsig
   ! group cross sections of the reactions (mf3 on nout, one list each)
   integer::irr,loc1
   call skipm(nocc)
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.3) then
         call tosend(nout,0,0,b)
         cycle
      endif
      irr=0
      do k=1,nr
         if (krmt(k).eq.mth) irr=k
      enddo
      ! the record just read is the list record of the section (no
      ! head record): coded tape, read it again as a list; binary
      ! tape, its values were read with it
      loc1=1
      if (nout.gt.0) then
         call skiprz(nout,-1)
         call listio(nout,0,0,b(loc1),nb,nwr)
      else
         nwr=nw
      endif
      do while (nb.ne.0)
         loc1=loc1+nwr
         call moreio(nout,0,0,b(loc1),nb,nwr)
      enddo
      if (irr.gt.0) then
         do k=1,min(ngn,nint(b(5)))
            sg(k,irr)=b(6+k)
         enddo
      endif
      call tosend(nout,0,0,b)
   enddo
   end subroutine rdsig

   subroutine rdall
   ! all the blocks of the material on nout into ctot (absolute)
   integer::irr,jrr,kk,ig1,ig2
   real(kr)::c
   irr=0
   call skipm(nocc)
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.mfo.or.n2h.eq.0) then
         call tosend(nout,0,0,b)
         cycle
      endif
      irr=irr+1
      nsub=n2h
      do isub=1,nsub
         call contio(nout,0,0,b,nb,nw)
         jrr=0
         if (l1h.eq.0) then
            do k=1,nr
               if (krmt(k).eq.l2h) jrr=k
            enddo
         endif
         call rdrow(ig1,ig2lo,ng2)
         do
            if (jrr.gt.0) then
               do kk=1,ng2
                  ig2=ig2lo+kk-1
                  c=b(6+kk)
                  if (irelco.ne.0) c=c*sg(ig1,irr)*sg(ig2,jrr)
                  ctot(itot(ig1,irr),itot(ig2,jrr))=c
                  ctot(itot(ig2,jrr),itot(ig1,irr))=c
               enddo
            endif
            if (ig1.ge.ngn) exit
            call rdrow(ig1,ig2lo,ng2)
         enddo
      enddo
      call tosend(nout,0,0,b)
   enddo
   end subroutine rdall

   subroutine skipm(nskip)
   ! position nout after the head record of the occurrence nskip of
   ! matd (its first section head is read by the caller)
   integer::nskip
   integer::nfound
   call repoz(nout)
   call tpidio(nout,0,0,b,nb,nw)
   nfound=0
   do
      call contio(nout,0,0,b,nb,nw)
      if (math.eq.-1) call error('jntcov','material not found',' ')
      if (math.eq.0) cycle
      if (math.eq.matd) nfound=nfound+1
      if (math.eq.matd.and.nfound.eq.nskip) exit
      call tomend(nout,0,0,b)
   enddo
   ! the head record just read is reread by the caller
   call tosend(nout,0,0,b)
   end subroutine skipm

   subroutine rdrow(igr,ilo,nval)
   ! read one row (list record) of a subsection into b
   integer::igr,ilo,nval
   loc=1
   call listio(nout,0,0,b(loc),nb,nwr)
   igr=n2h
   ilo=l2h
   nval=n1h
   do while (nb.ne.0)
      loc=loc+nwr
      call moreio(nout,0,0,b(loc),nb,nwr)
   enddo
   end subroutine rdrow

   subroutine wrrow
   ! write the row in b (as read by rdrow) on nscr7
   integer::istart
   istart=1
   call listio(0,nscr7,0,b(istart),nb,nwr)
   do while (nb.ne.0)
      istart=istart+nwr
      call moreio(0,nscr7,0,b(istart),nb,nwr)
   enddo
   end subroutine wrrow

   end subroutine jntcov

   subroutine cov34j
   !--------------------------------------------------------------------
   ! legord>1 (DLA, IAEA, 1 Dec 2026): collapse the union blocks (L,L1)
   ! of the lab legendre moments (covcal, covl34) to the user groups,
   !   cov(G,G') = sum_u,u' w_u w_u' covl34(u',u) / (W_G W_G'),
   ! as mt251 in covout (w: sigma*phi weights of musigc), relative to
   ! the group moments amg34 when irelco=1, and check the joint matrix
   ! of all the orders (N*ngn entries): negative variances, |r|>1 and
   ! eigenvalues of the correlation matrix (user groups).  With ireg=1
   ! the negative variances are taken in absolute value and the joint
   ! correlation matrix is regularized, R'=(R+delta I)/(1+delta); the
   ! same delta (dreg34) is then applied to the mt251 block in covout,
   ! so that mt251 is the (1,1) block of the joint matrix.  The result
   ! is kept in gbl34 for wrt34.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso,nsyse
   use util ! provides mess
   use mathm ! provides eigsym, ncmcor
   ! internals
   integer::nl,nb,ib,l,l1,ig,igp,ju,jup,n,i,j,np,ierg,nneg,ncor,nnege
   integer::nsm,ig1,ig2
   integer,dimension(:),allocatable::igu,ipv
   real(kr)::d,rc,emn,emx
   real(kr),dimension(:),allocatable::wg,w
   real(kr),dimension(:,:),allocatable::cj,rr
   ! ireg=2 (DLA, IAEA, 8 Dec 2026)
   real(kr),dimension(:,:),allocatable::rn
   integer::nitc,ierc
   real(kr)::distc,dcmxc,dshc
   character(60)::strng,strng2
   real(kr),parameter::tiny34=1.e-30_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   nl=nlab34
   nb=nl*(nl+1)/2
   if (allocated(gbl34)) deallocate(gbl34)
   allocate(gbl34(ngn,ngn,nb))
   gbl34=0
   allocate(igu(nunion),wg(ngn))
   wg=0
   do ju=1,nunion
      igu(ju)=0
      do ig=1,ngn
         if (un(ju).ge.egn(ig).and.un(ju).lt.egn(ig+1)) igu(ju)=ig
      enddo
      if (igu(ju).gt.0) wg(igu(ju))=wg(igu(ju))+w34(ju)
   enddo
   !--absolute group covariances
   do ib=1,nb
      do ju=1,nunion
         ig=igu(ju)
         if (ig.eq.0) cycle
         do jup=1,nunion
            igp=igu(jup)
            if (igp.eq.0) cycle
            gbl34(igp,ig,ib)=gbl34(igp,ig,ib)+&
              covl34(jup,ju,ib)*w34(ju)*w34(jup)
         enddo
      enddo
      do ig=1,ngn
         do igp=1,ngn
            d=wg(ig)*wg(igp)
            if (d.gt.zero) then
               gbl34(igp,ig,ib)=gbl34(igp,ig,ib)/d
            else
               gbl34(igp,ig,ib)=0
            endif
         enddo
      enddo
   enddo
   !--il0=1: blocks (0,l), cov(a_0(G),a_l(G')) with a_0 the relative
   !--magnitude (a_0=1), absolute in a_l; relative: divided by a_l(G')
   !--(DLA, IAEA, 1 Dec 2026)
   if (allocated(gz34)) deallocate(gz34)
   if (il0.ge.1) then
      allocate(gz34(ngn,ngn,nl))
      gz34=0
      do l1=1,nl
         do ju=1,nunion
            ig=igu(ju)
            if (ig.eq.0) cycle
            do jup=1,nunion
               igp=igu(jup)
               if (igp.eq.0) cycle
               gz34(igp,ig,l1)=gz34(igp,ig,l1)+&
                 covz34(jup,ju,l1)*w34(ju)*w34(jup)
            enddo
         enddo
         do ig=1,ngn
            do igp=1,ngn
               d=wg(ig)*wg(igp)
               if (d.gt.zero) then
                  gz34(igp,ig,l1)=gz34(igp,ig,l1)/d
               else
                  gz34(igp,ig,l1)=0
               endif
               if (irelco.ne.0) then
                  if (abs(amg34(l1,igp)).gt.tiny34) then
                     gz34(igp,ig,l1)=gz34(igp,ig,l1)/amg34(l1,igp)
                  else
                     gz34(igp,ig,l1)=0
                  endif
               endif
            enddo
         enddo
      enddo
      emx=0
      do l1=1,nl
         do ig=1,ngn
            do igp=1,ngn
               emx=max(emx,abs(gz34(igp,ig,l1)))
            enddo
         enddo
      enddo
      write(nsyso,'(/'' il0=1: blocks (0,l), l=1 to'',i3,'' of mt'',i3,&
        &'', cov(a_0,a_l(lab)), a_0 = relative magnitude of mt'',i2,&
        &''; largest |value|'',1p,e10.3)') nl,mtl34,mt34,emx
      write(nsyso,'('' (the variance of a_0 is the mf33 one: the (0,l)'',&
        &'' blocks are not included in the joint check and are not'',&
        &'' regularized)'')')
      if (z00m34.gt.1.e-10_kr) then
         write(strng,'(''mf34/mt'',i2.2,'' (0,0) blocks not null: max'',&
           &1p,e10.3)') mt34,z00m34
         call mess('cov34j',strng,&
           'ignored (ENDF-102 34.3: the cross section covariance is in mf33)')
      endif
   endif

   !--il0=2 (DLA, IAEA, 3 Dec 2026)
   if (il0.eq.2) call cov295(igu)

   !--relative covariances
   nsm=0
   if (irelco.ne.0) then
      ib=0
      do l=1,nl
         do l1=l,nl
            ib=ib+1
            do ig=1,ngn
               do igp=1,ngn
                  d=amg34(l,ig)*amg34(l1,igp)
                  if (abs(d).gt.tiny34) then
                     gbl34(igp,ig,ib)=gbl34(igp,ig,ib)/d
                  else
                     if (gbl34(igp,ig,ib).ne.zero.and.l.eq.l1.and.&
                       ig.eq.igp) nsm=nsm+1
                     gbl34(igp,ig,ib)=0
                  endif
               enddo
            enddo
         enddo
      enddo
   endif
   !--joint matrix cj((l-1)*ngn+ig,(l1-1)*ngn+igp)
   n=nl*ngn
   allocate(cj(n,n),w(n),ipv(n))
   ib=0
   do l=1,nl
      do l1=l,nl
         ib=ib+1
         do ig=1,ngn
            do igp=1,ngn
               cj((l-1)*ngn+ig,(l1-1)*ngn+igp)=gbl34(igp,ig,ib)
               cj((l1-1)*ngn+igp,(l-1)*ngn+ig)=gbl34(igp,ig,ib)
            enddo
         enddo
      enddo
   enddo
   !--checks on the evaluated values
   nneg=0
   ig1=0
   ig2=0
   ncor=0
   np=0
   do i=1,n
      if (cj(i,i).lt.zero) then
         nneg=nneg+1
         if (ig1.eq.0) ig1=i
         ig2=i
      endif
      if (cj(i,i).gt.zero) then
         np=np+1
         ipv(np)=i
      endif
   enddo
   do i=1,np
      do j=i+1,np
         rc=cj(ipv(i),ipv(j))/sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
         if (abs(rc).gt.1.000001_kr) ncor=ncor+1
      enddo
   enddo
   nnege=0
   emn=0
   emx=0
   if (np.gt.0) then
      allocate(rr(np,np))
      do i=1,np
         do j=1,np
            rr(i,j)=cj(ipv(i),ipv(j))/&
              sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
         enddo
      enddo
      call eigsym(np,rr,w,ierg)
      emn=w(1)
      emx=w(np)
      do i=1,np
         if (w(i).lt.-epsreg*w(np)) nnege=nnege+1
      enddo
      deallocate(rr)
   endif
   write(nsyso,'(/'' eigenvalues of the joint correlation matrix'',&
     &'' (user groups) of mt'',i3,'' (l=1 to'',i3,'';'',i5,&
     &'' entries with variance>0): min'',1p,e11.3,'', max'',e11.3,&
     &'', negative'',i4)') mtl34,nl,np,emn,emx,nnege
   !--optional regularization (ireg=1 shift; ireg=2 nearest correlation
   !--matrix, DLA, IAEA, 8 Dec 2026)
   dreg34=0
   nabs34=0
   ncm34=.false.
   if (allocated(rg34)) deallocate(rg34)
   if (ireg.ge.1) then
      do i=1,n
         if (cj(i,i).lt.zero) then
            cj(i,i)=-cj(i,i)
            nabs34=nabs34+1
         endif
      enddo
      np=0
      do i=1,n
         if (cj(i,i).gt.zero) then
            np=np+1
            ipv(np)=i
         endif
      enddo
      if (np.gt.0.and.(nnege.gt.0.or.nabs34.gt.0)) then
         allocate(rr(np,np))
         do i=1,np
            do j=1,np
               rr(i,j)=cj(ipv(i),ipv(j))/&
                 sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
            enddo
         enddo
         ! ireg=2: copy, |r|>1 clipped (DLA, IAEA, 8 Dec 2026)
         if (ireg.eq.2.and.np.le.njncm) then
            allocate(rn(np,np))
            do i=1,np
               do j=1,np
                  rn(i,j)=max(-one,min(one,rr(i,j)))
               enddo
            enddo
         else if (ireg.eq.2) then
            write(strng,'(''mt'',i4,'': joint matrix of'',i6,'' rows'')')&
              mtl34,np
            call mess('cov34j',strng,'ireg=2 too large: ireg=1 (shift) used')
         endif
         call eigsym(np,rr,w,ierg)
         if (w(1).lt.-epsreg*w(np).and.allocated(rn)) then
            ! nearest correlation matrix of the joint matrix of the
            ! orders (DLA, IAEA, 8 Dec 2026)
            call ncmcor(np,rn,etancm,ncmtol,ncmit,nitc,distc,&
              dcmxc,dshc,ierc,nsyse)
            ncm34=.true.
            do i=1,np
               do j=1,np
                  if (i.ne.j) cj(ipv(i),ipv(j))=rn(i,j)*&
                    sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
               enddo
            enddo
            ! correlations of the (1,1) block for mt251 in covout
            allocate(rg34(ngn,ngn))
            rg34=0
            do i=1,np
               do j=1,np
                  if (ipv(i).le.ngn.and.ipv(j).le.ngn) rg34(ipv(i),ipv(j))=&
                    rn(i,j)
               enddo
            enddo
            write(nsyso,'('' regularized (ireg=2, nearest correlation'',&
              &'' matrix):'',i6,'' iterations, distance'',1p,e10.3,&
              &'', largest change of a correlation'',e10.3,&
              &'', final shift'',e10.3)') nitc,distc,dcmxc,dshc
            if (ierc.eq.1) then
               ! not converged: shift as ireg=1 on the last iterate
               ! (DLA, IAEA, 9 Dec 2026)
               write(strng,'(''mt'',i4,'': ireg=2 not converged, shift'',&
                 &1p,e10.3)') mtl34,dshc
               call mess('cov34j',strng,&
                 'ireg=1 on the last iterate: use with caution')
            endif
         else if (w(1).lt.-epsreg*w(np)) then
            dreg34=-w(1)+epsreg*w(np)
            do i=1,np
               do j=1,np
                  if (i.ne.j) cj(ipv(i),ipv(j))=cj(ipv(i),ipv(j))/(one+dreg34)
               enddo
            enddo
            write(nsyso,'('' regularized (ireg=1): delta='',1p,e10.3,&
              &'', correlations divided by'',0p,f8.4,&
              &'', lowest eigenvalue now'',1p,e10.3)') dreg34,one+dreg34,&
              epsreg*w(np)/(one+dreg34)
         endif
         deallocate(rr)
         if (allocated(rn)) deallocate(rn)
      endif
      if (nabs34.gt.0) write(nsyso,'('' ireg='',i1,'':'',i5,'' negative'',&
        &'' variances taken in absolute value'')') ireg,nabs34
      ib=0
      do l=1,nl
         do l1=l,nl
            ib=ib+1
            do ig=1,ngn
               do igp=1,ngn
                  gbl34(igp,ig,ib)=cj((l-1)*ngn+ig,(l1-1)*ngn+igp)
               enddo
            enddo
         enddo
      enddo
   endif
   !--messages
   if (nneg.gt.0.or.ncor.gt.0.or.nnege.gt.0) then
      write(strng,'(''mt'',i4,'' (joint, l=1-'',i2,''):'',i5,&
        &'' negative variances'')') mtl34,nl,nneg
      write(strng2,'(i6,'' |r|>1;'',i5,'' neg. eigenvalues'')') ncor,nnege
      call mess('cov34j',strng,strng2)
      if (ncm34) then
         ! (DLA, IAEA, 8 Dec 2026)
         call mess('cov34j','invalid covariance matrix (evaluation issue),',&
           'nearest correlation matrix (ireg=2)')
      else if (ireg.ge.1) then
         write(strng2,'(''abs value, correlations /'',f8.4,'' (ireg=1)'')')&
           one+dreg34
         call mess('cov34j','invalid covariance matrix (evaluation issue),',&
           strng2)
      else
         call mess('cov34j','invalid covariance matrix (evaluation issue),',&
           'values not changed')
      endif
   endif
   if (nsm.gt.0) then
      write(strng,'(''mt'',i4,'':'',i5,'' variances with |a_l|<1e-30'')')&
        mtl34,nsm
      call mess('cov34j',strng,'set to 0; absolute covariances (irelco=0) advised')
   endif
   deallocate(igu,wg,cj,w,ipv)
   return
   end subroutine cov34j

   subroutine cov295(igu)
   !--------------------------------------------------------------------
   ! il0=2 (DLA, IAEA, 3 Dec 2026): covariance of s_l = sigma*a_l,
   ! l=0..nlab34 (lab), on the union grid (= the fine grid U of nin),
   ! collapsed to the user groups with phi weights:
   !   d s_l(u) = sigma_u (b_l(u) x_u + d b_l(u)),  x = dsigma/sigma,
   !   b_0 = 1 (d b_0 = 0), b_1 = lab mu-bar (amul), b_l = mlab34,
   !   cov(s_l(u),s_l1(v)) phi_u phi_v = w_u w_v [ b_l(u) b_l1(v) X(u,v)
   !     + b_l(u) Z_l1(v,u) + b_l1(v) Z_l(u,v) + C_l,l1(u,v) ]
   ! with w = sigma*phi (w34), X the relative mf33 covariance of mt34
   ! on U (nin), Z_l(u,v) = cov(b_l(u),a_0(v)) (the (0,l) blocks,
   ! covz34; a_0 = relative magnitude) and C the (l,l1) blocks (covl34);
   !   cov(S_l(G),S_l1(G')) = sum_u,v ... / (phi_G phi_G').
   ! First-order (linear) propagation, as the rest of errorr.  Blocks
   ! (l,l1), l<=l1, in gs34(G',G,ib); relative to sg34 when irelco=1.
   ! Checks: sigma_u of this run against the mf3 of nin (same tapes and
   ! weights in both runs), and the joint matrix of all the orders
   ! (negative variances, |r|>1, eigenvalues of the correlation
   ! matrix); no regularization.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides mess
   use mathm ! provides eigsym
   ! externals
   integer::igu(nunion)
   ! internals
   integer::nl,nbs,ib,ib1,l,l1,ju,jup,ig,igp,iu,iup,n,i,j,np,ierg
   integer::nneg,ncor,nnege,igmx,nsm
   integer,dimension(:,:),allocatable::ibx,ibl
   integer,dimension(:),allocatable::ipv
   real(kr)::wu,wv,x,v,d,su,dmx,rc,emn,emx,fx,fs,fc,ft,fxm,smx
   real(kr),dimension(:),allocatable::wf,w,fl34,ww
   real(kr),dimension(:,:),allocatable::bu,cj,rr,vx,vs,vc
   character(60)::strng,strng2
   real(kr),parameter::tiny34=1.e-30_kr
   real(kr),parameter::zero=0

   nl=nlab34
   nbs=(nl+1)*(nl+2)/2
   allocate(ibx(0:nl,0:nl),ibl(nl,nl))
   ib=0
   do l=0,nl
      do l1=l,nl
         ib=ib+1
         ibx(l,l1)=ib
         ibx(l1,l)=ib
      enddo
   enddo
   ib=0
   do l=1,nl
      do l1=l,nl
         ib=ib+1
         ibl(l,l1)=ib
      enddo
   enddo
   !--union moments b_l(u), l=0..nl, and group fluxes
   allocate(bu(0:nl,nunion),wf(ngn),fl34(nunion))
   wf=0
   ! union flux consistent with w34 (mubgrp; grpav without pendf)
   do ju=1,nunion
      if (npend.ne.0) then
         fl34(ju)=fu34(ju)
      else
         fl34(ju)=flx(ju)
      endif
   enddo
   do ju=1,nunion
      bu(0,ju)=1
      bu(1,ju)=amul(ju)
      do l=2,nl
         bu(l,ju)=mlab34(l,ju)
      enddo
      if (igu(ju).gt.0) wf(igu(ju))=wf(igu(ju))+fl34(ju)
   enddo
   !--check sigma_u (this run) against the mf3 of nin, where sigma is
   !--above 1e-6 of its largest value (the integrations differ on the
   !--steep tails, e.g. mt51 at 17 MeV, 1e-14 b)
   dmx=0
   igmx=0
   smx=maxval(abs(su34))
   do ju=1,nunion
      iu=iu34(ju)
      if (fl34(ju).le.zero) cycle
      su=w34(ju)/fl34(ju)
      if (abs(su34(iu)).gt.1.e-6_kr*smx) then
         d=abs(su/su34(iu)-1)
         if (d.gt.dmx) then
            dmx=d
            igmx=ju
         endif
      endif
   enddo
   write(nsyso,'(/'' il0=2: sigma of mt'',i2,'' on the union grid'',&
     &'' against the mf3 of nin: largest |rel.diff|'',1p,e10.2,&
     &'' (sigma > 1e-6 max)'')') mt34,dmx
   if (dmx.gt.1.e-3_kr) then
      write(strng,'(''il0=2: sigma differs from nin by'',1p,e10.2,&
        &'' at'',e12.4,'' eV'')') dmx,un(igmx)
      call mess('cov295',strng,'same pendf/gendf, weight and'//&
        ' temperature in both runs?')
   endif
   !--group blocks; vx, vs, vc: diagonal parts of the (l,l) variances
   !--(x term, shape term, cross terms) for the printed breakdown
   if (allocated(gs34)) deallocate(gs34)
   allocate(gs34(ngn,ngn,nbs))
   gs34=0
   allocate(vx(0:nl,ngn),vs(0:nl,ngn),vc(0:nl,ngn))
   vx=0
   vs=0
   vc=0
   do ju=1,nunion
      ig=igu(ju)
      if (ig.eq.0) cycle
      iu=iu34(ju)
      wu=w34(ju)
      do jup=1,nunion
         igp=igu(jup)
         if (igp.eq.0) cycle
         iup=iu34(jup)
         wv=w34(jup)
         x=xu34(iu,iup)
         do l=0,nl
            do l1=l,nl
               ib=ibx(l,l1)
               v=bu(l,ju)*bu(l1,jup)*x
               fx=v
               fc=0
               fs=0
               if (l1.ge.1) fc=fc+bu(l,ju)*covz34(jup,ju,l1)
               if (l.ge.1) fc=fc+bu(l1,jup)*covz34(ju,jup,l)
               if (l.ge.1) fs=covl34(jup,ju,ibl(l,l1))
               gs34(igp,ig,ib)=gs34(igp,ig,ib)+wu*wv*(fx+fc+fs)
               if (l.eq.l1.and.ig.eq.igp) then
                  vx(l,ig)=vx(l,ig)+wu*wv*fx
                  vc(l,ig)=vc(l,ig)+wu*wv*fc
                  vs(l,ig)=vs(l,ig)+wu*wv*fs
               endif
            enddo
         enddo
      enddo
   enddo
   do ib=1,nbs
      do ig=1,ngn
         do igp=1,ngn
            d=wf(ig)*wf(igp)
            if (d.gt.zero) then
               gs34(igp,ig,ib)=gs34(igp,ig,ib)/d
            else
               gs34(igp,ig,ib)=0
            endif
         enddo
      enddo
   enddo
   do ig=1,ngn
      d=wf(ig)*wf(ig)
      do l=0,nl
         if (d.gt.zero) then
            vx(l,ig)=vx(l,ig)/d
            vc(l,ig)=vc(l,ig)/d
            vs(l,ig)=vs(l,ig)/d
         endif
      enddo
   enddo
   !--(0,0) block of mt291: relative covariance of sigma in the user
   !--groups, sum_u,v w_u w_v X(u,v) / (W_G W_G'), W = sum of w
   if (allocated(gx34)) deallocate(gx34)
   allocate(gx34(ngn,ngn),ww(ngn))
   gx34=0
   ww=0
   do ju=1,nunion
      if (igu(ju).gt.0) ww(igu(ju))=ww(igu(ju))+w34(ju)
   enddo
   do ju=1,nunion
      ig=igu(ju)
      if (ig.eq.0) cycle
      do jup=1,nunion
         igp=igu(jup)
         if (igp.eq.0) cycle
         gx34(igp,ig)=gx34(igp,ig)+w34(ju)*w34(jup)*xu34(iu34(ju),iu34(jup))
      enddo
   enddo
   do ig=1,ngn
      do igp=1,ngn
         d=ww(ig)*ww(igp)
         if (d.gt.zero) then
            gx34(igp,ig)=gx34(igp,ig)/d
         else
            gx34(igp,ig)=0
         endif
      enddo
   enddo
   deallocate(ww)

   !--printed breakdown of the relative variances (percent sd and the
   !--part of the variance from each term) for l=1 and l=0
   write(nsyso,'(/'' mt'',i3,'': relative sd (%) of sigma*a_l and'',&
     &'' fractions of the variance''/&
     &'' (x: mf33 sigma term; c: cross terms (0,l); s: shape term'',&
     &'' (l,l)); l=0 is the mf33 sd''/&
     &'' group  lower energy   sd(l=0)   sd(l=1)  x(l=1)  c(l=1)'',&
     &''  s(l=1)'')') mts34
   fxm=0
   do ig=1,ngn
      ft=vx(1,ig)+vc(1,ig)+vs(1,ig)
      fx=0
      fc=0
      fs=0
      if (ft.ne.zero) then
         fx=vx(1,ig)/ft
         fc=vc(1,ig)/ft
         fs=vs(1,ig)/ft
         if (abs(fc).gt.abs(fxm)) fxm=fc
      endif
      su=0
      if (abs(sg34(0,ig)).gt.tiny34.and.gs34(ig,ig,1).gt.zero)&
        su=100*sqrt(gs34(ig,ig,1))/abs(sg34(0,ig))
      d=0
      if (abs(sg34(1,ig)).gt.tiny34.and.ft.gt.zero)&
        d=100*sqrt(ft)/abs(sg34(1,ig))
      write(nsyso,'(i5,1p,e13.4,0p,2f10.3,3f8.3)') ig,egn(ig),su,d,&
        fx,fc,fs
   enddo
   write(nsyso,'('' largest |fraction| of the l=1 variance from the'',&
     &'' cross terms:'',f8.3)') abs(fxm)
   !--relative covariances
   nsm=0
   if (irelco.ne.0) then
      do l=0,nl
         do l1=l,nl
            ib=ibx(l,l1)
            do ig=1,ngn
               do igp=1,ngn
                  d=sg34(l,ig)*sg34(l1,igp)
                  if (abs(d).gt.tiny34) then
                     gs34(igp,ig,ib)=gs34(igp,ig,ib)/d
                  else
                     if (gs34(igp,ig,ib).ne.zero.and.l.eq.l1.and.&
                       ig.eq.igp) nsm=nsm+1
                     gs34(igp,ig,ib)=0
                  endif
               enddo
            enddo
         enddo
      enddo
   endif
   !--joint matrix check (all the orders l=0..nl, user groups)
   n=(nl+1)*ngn
   allocate(cj(n,n),w(n),ipv(n))
   do l=0,nl
      do l1=l,nl
         ib=ibx(l,l1)
         do ig=1,ngn
            do igp=1,ngn
               cj(l*ngn+ig,l1*ngn+igp)=gs34(igp,ig,ib)
               cj(l1*ngn+igp,l*ngn+ig)=gs34(igp,ig,ib)
            enddo
         enddo
      enddo
   enddo
   nneg=0
   np=0
   do i=1,n
      if (cj(i,i).lt.zero) nneg=nneg+1
      if (cj(i,i).gt.zero) then
         np=np+1
         ipv(np)=i
      endif
   enddo
   ncor=0
   do i=1,np
      do j=i+1,np
         rc=cj(ipv(i),ipv(j))/sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
         if (abs(rc).gt.1.000001_kr) ncor=ncor+1
      enddo
   enddo
   nnege=0
   emn=0
   emx=0
   if (np.gt.0) then
      allocate(rr(np,np))
      do i=1,np
         do j=1,np
            rr(i,j)=cj(ipv(i),ipv(j))/&
              sqrt(cj(ipv(i),ipv(i))*cj(ipv(j),ipv(j)))
         enddo
      enddo
      call eigsym(np,rr,w,ierg)
      emn=w(1)
      emx=w(np)
      do i=1,np
         if (w(i).lt.-epsreg*w(np)) nnege=nnege+1
      enddo
      deallocate(rr)
   endif
   write(nsyso,'(/'' eigenvalues of the joint correlation matrix'',&
     &'' (user groups) of mt'',i3,'' (l=0 to'',i3,'';'',i5,&
     &'' entries with variance>0): min'',1p,e11.3,'', max'',e11.3,&
     &'', negative'',i4)') mts34,nl,np,emn,emx,nnege
   if (nneg.gt.0.or.ncor.gt.0.or.nnege.gt.0) then
      write(strng,'(''mt'',i4,'' (joint, l=0-'',i2,''):'',i5,&
        &'' negative variances'')') mts34,nl,nneg
      write(strng2,'(i6,'' |r|>1;'',i5,'' neg. eigenvalues'')') ncor,nnege
      call mess('cov295',strng,strng2)
      call mess('cov295','invalid covariance matrix (evaluation issue),',&
        'values not changed (no regularization for il0=2)')
   endif
   if (nsm.gt.0) then
      write(strng,'(''mt'',i4,'':'',i5,'' variances with |sigma*a_l|'',&
        &''<1e-30'')') mts34,nsm
      call mess('cov295',strng,'set to 0; absolute covariances (irelco=0) advised')
   endif
   deallocate(ibx,ibl,bu,wf,fl34,vx,vs,vc,cj,w,ipv)
   return
   end subroutine cov295

   subroutine wrt34
   !--------------------------------------------------------------------
   ! legord>1: write mf34/mtl34 with the blocks (L,L1), L<=L1, of the
   ! lab legendre moments, as the mf34/mt251 section of covout: a head
   ! record (za,awr,0,irelco,nlab34,number of blocks), then for each
   ! block a cont record (0,0,mtl34,L,L1,ngn) and the rows (list
   ! records 0,0,ng2,ig2lo,ng2,ig, zero rows skipped except the last)
   ! (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   ! internals
   integer::nl,nbk,ib,l,l1,ig,igp,ig2lo,ng2,nb,nw,i,nc,ibase,iw,l0,l1lo
   real(kr),dimension(:),allocatable::b,brow
   real(kr),parameter::zero=0

   nl=nlab34
   nbk=nl*(nl+1)/2
   ! il0=1: the blocks (0,l1) first (DLA, IAEA, 1 Dec 2026)
   l0=1
   if (il0.ge.1) then
      nbk=nbk+nl
      l0=0
   endif
   ! il0=2: also the (0,0) block (relative covariance of sigma), as
   ! mt295 (DLA, IAEA, 3 Dec 2026)
   if (il0.eq.2) nbk=nbk+1
   allocate(b(ngn+50),brow(ngn))
   math=matd
   mfh=34
   mth=mtl34
   b(1)=za
   b(2)=awr
   b(3)=0
   b(4)=irelco
   b(5)=nl
   b(6)=nbk
   call contio(0,nout,0,b,nb,nw)
   ib=0
   do l=l0,nl
      l1lo=max(l,1)
      if (il0.eq.2) l1lo=l
      do l1=l1lo,nl
         if (l.gt.0) ib=ib+1
         b(1)=0
         b(2)=0
         b(3)=mtl34
         b(4)=l
         b(5)=l1
         b(6)=ngn
         call contio(0,nout,0,b,nb,nw)
         if (iprint.ne.0) then
            if (irelco.eq.0) write(nsyso,'(/'' absolute covariance'',&
              &'' ( mt'',i3,'' , ig , mt'',i3,'' , igp ), legendre'',&
              &'' components '',i2,'' and '',i2)') mtl34,mtl34,l,l1
            if (irelco.ne.0) write(nsyso,'(/'' relative covariance'',&
              &'' ( mt'',i3,'' , ig , mt'',i3,'' , igp ), legendre'',&
              &'' components '',i2,'' and '',i2)') mtl34,mtl34,l,l1
         endif
         do ig=1,ngn
            do igp=1,ngn
               if (l.eq.0.and.l1.eq.0) then
                  brow(igp)=gx34(igp,ig)
               else if (l.eq.0) then
                  brow(igp)=gz34(igp,ig,l1)
               else
                  brow(igp)=gbl34(igp,ig,ib)
               endif
            enddo
            ig2lo=0
            ng2=0
            do igp=1,ngn
               if (brow(igp).ne.zero) then
                  if (ig2lo.eq.0) ig2lo=igp
                  ng2=igp
               endif
            enddo
            if (ng2.eq.0.and.ig.lt.ngn) cycle
            if (ng2.eq.0) then
               ig2lo=ig
               ng2=ig
            endif
            b(1)=0
            b(2)=0
            b(3)=ng2-ig2lo+1
            b(4)=ig2lo
            b(5)=ng2-ig2lo+1
            b(6)=ig
            do igp=ig2lo,ng2
               b(6+igp-ig2lo+1)=brow(igp)
            enddo
            nw=6+ng2-ig2lo+1
            iw=1
            call listio(0,nout,0,b(iw),nb,nw)
            do while (nb.ne.0)
               iw=iw+nw
               call moreio(0,nout,0,b(iw),nb,nw)
            enddo
            if (iprint.ne.0) then
               ibase=6
               nw=ng2-ig2lo+1
               i=ig2lo
               do while (nw.gt.0)
                  nc=min(nw,6)
                  write(nsyso,'(i4,i6,1p,6e11.3)') ig,i,&
                    (b(ibase+iw),iw=1,nc)
                  ibase=ibase+nc
                  i=i+nc
                  nw=nw-nc
               enddo
            endif
         enddo
      enddo
   enddo
   call asend(nout,0)
   deallocate(b,brow)
   return
   end subroutine wrt34

   subroutine wrt295
   !--------------------------------------------------------------------
   ! il0=2 (DLA, IAEA, 3 Dec 2026): write mf34/mts34 (295 for mt2, 296
   ! for mt51) with the blocks (l,l1), 0<=l<=l1<=nlab34, of sigma*a_l,
   ! as wrt34: a head record (za,awr,0,irelco,nlab34,number of blocks),
   ! then for each block a cont record (0,0,mts34,l,l1,ngn) and the rows
   ! (list records 0,0,ng2,ig2lo,ng2,ig, zero rows skipped except the
   ! last).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   ! internals
   integer::nl,nbs,ib,l,l1,ig,igp,ig2lo,ng2,nb,nw,i,nc,ibase,iw
   real(kr),dimension(:),allocatable::b,brow
   real(kr),parameter::zero=0

   nl=nlab34
   nbs=(nl+1)*(nl+2)/2
   allocate(b(ngn+50),brow(ngn))
   math=matd
   mfh=34
   mth=mts34
   b(1)=za
   b(2)=awr
   b(3)=0
   b(4)=irelco
   b(5)=nl
   b(6)=nbs
   call contio(0,nout,0,b,nb,nw)
   ib=0
   do l=0,nl
      do l1=l,nl
         ib=ib+1
         b(1)=0
         b(2)=0
         b(3)=mts34
         b(4)=l
         b(5)=l1
         b(6)=ngn
         call contio(0,nout,0,b,nb,nw)
         if (iprint.ne.0) then
            if (irelco.eq.0) write(nsyso,'(/'' absolute covariance'',&
              &'' ( mt'',i3,'' , ig , mt'',i3,'' , igp ), sigma*a_l,'',&
              &'' l = '',i2,'' and '',i2)') mts34,mts34,l,l1
            if (irelco.ne.0) write(nsyso,'(/'' relative covariance'',&
              &'' ( mt'',i3,'' , ig , mt'',i3,'' , igp ), sigma*a_l,'',&
              &'' l = '',i2,'' and '',i2)') mts34,mts34,l,l1
         endif
         do ig=1,ngn
            do igp=1,ngn
               brow(igp)=gs34(igp,ig,ib)
            enddo
            ig2lo=0
            ng2=0
            do igp=1,ngn
               if (brow(igp).ne.zero) then
                  if (ig2lo.eq.0) ig2lo=igp
                  ng2=igp
               endif
            enddo
            if (ng2.eq.0.and.ig.lt.ngn) cycle
            if (ng2.eq.0) then
               ig2lo=ig
               ng2=ig
            endif
            b(1)=0
            b(2)=0
            b(3)=ng2-ig2lo+1
            b(4)=ig2lo
            b(5)=ng2-ig2lo+1
            b(6)=ig
            do igp=ig2lo,ng2
               b(6+igp-ig2lo+1)=brow(igp)
            enddo
            nw=6+ng2-ig2lo+1
            iw=1
            call listio(0,nout,0,b(iw),nb,nw)
            do while (nb.ne.0)
               iw=iw+nw
               call moreio(0,nout,0,b(iw),nb,nw)
            enddo
            if (iprint.ne.0) then
               ibase=6
               nw=ng2-ig2lo+1
               i=ig2lo
               do while (nw.gt.0)
                  nc=min(nw,6)
                  write(nsyso,'(i4,i6,1p,6e11.3)') ig,i,&
                    (b(ibase+iw),iw=1,nc)
                  ibase=ibase+nc
                  i=i+nc
                  nw=nw-nc
               enddo
            endif
         enddo
      enddo
   enddo
   call asend(nout,0)
   deallocate(b,brow)
   return
   end subroutine wrt295

   subroutine sigc(ncg,ncm,nun,csig,cflx,b,egt,flux,sig)
   !--------------------------------------------------------------------
   ! Calculate the coarse group cross sections.
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides repoz,closz,sigfig,error
   use endf ! provides endf routines and variables
   ! externals
   integer::ncg,ncm,nun
   real(kr)::csig(ncg,ncm),cflx(ncg),b(*),egt(nun+1),flux(nun),sig(nun+1)
   ! internals
   integer::nb,nw,ngnp1,i,np,loc,nun1,ngn1,ig,jg,ix,il,l,ndiff,mtd
   integer::mtl,nmtl,k,ibase,ip,nwds,nmtst,nmtend,ic,nline,ia,izero
   character(60)::strng
   real(kr),dimension(:),allocatable::sg
   real(kr)::a1,a2,a3,d,dmx
   integer::k31
   character(2)::hmt='mt'
   real(kr)::c(6)
   integer::matp(80)

   izero=0

   !--put the coarse group structure on nout, ala groupr
   if (nlump.ne.0) then
      call repoz(nscr3)
      call closz(nscr3)
   endif
   if (nout.ne.0) then
      math=matd
      mfh=1
      mth=451
      b(1)=za
      b(2)=awr
      b(3)=iverf
      ! modified (DLA, IAEA)
      b(4)=irelco
      b(5)=-11
      if (mfcov.eq.40) b(5)=-14
      b(6)=0
      call contio(0,nout,0,b,nb,nw)
      b(1)=tempin
      b(2)=0
      b(3)=ngn
      b(4)=0
      nw=6
      ngnp1=ngn+1
      do i=1,ngnp1
         nw=nw+1
         b(nw)=egn(i)
      enddo
      np=nw-6
      b(5)=np
      loc=1
      call listio (0,nout,0,b(loc),nb,nw)
      do while (nb.ne.0)
         loc=loc+nw
         call moreio(0,nout,0,b(loc),nb,nw)
      enddo
      call asend(nout,0)
      call afend(nout,0)
   endif

   !--initialize
   allocate(sg(nunion))
   nun1=nunion+1
   do i=1,nun1
      egt(i)=sigfig(egt(i),ndig,0)
   enddo
   ngn1=ngn+1
   do i=1,ngn1
      egn(i)=sigfig(egn(i),ndig,0)
   enddo
   ! calculate coarse group flux
   ! mfcov=31: weight sigma_f*phi of nu-bar (DLA, IAEA, 1 Dec 2026)
   do ig=1,ngn
      cflx(ig)=0
      do jg=1,nunion
         if (egt(jg).ge.egn(ig).and.egt(jg).lt.egn(ig+1)) then
            if (mfcov.eq.31) then
               cflx(ig)=cflx(ig)+wsf31(jg)
            else
               cflx(ig)=cflx(ig)+flux(jg)
            endif
         endif
      enddo
   enddo

   !--loop over all reaction types.
   !--compute cross-group cross sections and write on output tape.
   do ix=1,nmt1
      if (mts(ix).ge.851.and.mts(ix).le.870) then
         l=0
         do il=1,nlump
            mtl=lump(1+2*(il-1))
            if (mtl.eq.mts(ix)) l=il
         enddo
         if (l.eq.0) then
            write(strng,'(''covariance reaction'',i4)') mts(ix)
            call error('sigc',strng,'missing from lumping table.)')
         endif
         nmtl=lump(1+2*(l-1)+1)
         do jg=1,nunion
            sig(jg)=0
         enddo
         do k=1,nmtl
            mtd=lmt(nlmt*(l-1)+k)
            call rdsig(mats(ix),mtd,izero,izero,b,sg)
            do jg=1,nunion
               sig(jg)=sig(jg)+sg(jg)
            enddo
         enddo
      else
         call rdsig(mats(ix),mts(ix),mzap(ix),mlfs(ix),b,sig)
         ! mf40: izam of the product as on the gendf tape; 10*izap+lfs
         ! (as before) for izap=0 (DLA, IAEA, 30 Nov 2026)
         if (mfcov.eq.40) then
            c2zap(ix)=10*mzap(ix)+mlfs(ix)
            if (mzap(ix).ne.0) c2zap(ix)=c2gend
         endif
      endif
      do ig=1,ngn
         csig(ig,ix)=0
         do jg=1,nunion
            if (egt(jg).ge.egn(ig).and.egt(jg).lt.egn(ig+1)) then
               if (mfcov.eq.31) then
                  csig(ig,ix)=csig(ig,ix)+sig(jg)*wsf31(jg)
               else
                  csig(ig,ix)=csig(ig,ix)+sig(jg)*flux(jg)
               endif
            endif
         enddo
         if (cflx(ig).gt.0) then
            csig(ig,ix)=csig(ig,ix)/cflx(ig)
         else
            csig(ig,ix)=0
         endif
      enddo
      ! mfcov=31 with gendf and pendf: group nu-bar of the gendf and
      ! from mf1 and the pendf, printed for comparison (DLA, IAEA,
      ! 1 Dec 2026)
      if (mfcov.eq.31.and.igd31.eq.1.and.npend.ne.0.and.mats(ix).eq.0.and.&
        (mts(ix).eq.452.or.mts(ix).eq.455.or.mts(ix).eq.456)) then
         k31=1
         if (mts(ix).eq.455) k31=2
         if (mts(ix).eq.456) k31=3
         write(nsyso,'(/'' mt'',i3,'': group nu-bar of the gendf tape'',&
           &'' and from mf1 and the pendf sigma_f''/&
           &'' group  lower energy        gendf     mf1+pendf   rel.diff'')')&
           mts(ix)
         dmx=0
         do ig=1,ngn
            a1=0
            a2=0
            do jg=1,nunion
               if (egt(jg).ge.egn(ig).and.egt(jg).lt.egn(ig+1)) then
                  a1=a1+vnu31(jg,k31)
                  a2=a2+sfp31(jg)
               endif
            enddo
            a3=0
            if (a2.ne.0) a3=a1/a2
            d=0
            if (csig(ig,ix).ne.0) d=a3/csig(ig,ix)-1
            dmx=max(dmx,abs(d))
            write(nsyso,'(i5,1p,e14.5,2e13.5,e11.2)') ig,egn(ig),&
              csig(ig,ix),a3,d
         enddo
         write(nsyso,'('' largest |rel.diff|'',1p,e10.2)') dmx
      endif
      if (nout.ne.0.and.mats(ix).eq.0) then
         math=matd
         mfh=3
         mth=mts(ix)
         b(1)=za
         ! mf40: c2 is the izam of the product as on the gendf tape (0
         ! otherwise), l1 = izap and l2 = lfs (as in ENDF-6 mf10; they
         ! were 0); one section per subsection (final state), the mt is
         ! repeated when ns>1 (DLA, IAEA, 30 Nov 2026)
         b(2)=c2zap(ix)
         b(3)=0
         b(4)=0
         if (mfcov.eq.40) then
            b(3)=mzap(ix)
            b(4)=mlfs(ix)
         endif
         b(5)=ngn
         b(6)=0
         ibase=6
         ip=0
         do ig=1,ngn
            ip=ip+1
            b(ibase+ip)=csig(ig,ix)
            if (ip.ge.npage.or.ig.ge.ngn) then
               if (ibase.ne.0) then
                  call listio(0,nout,0,b,nb,nwds)
                  ibase=0
                  ip=0
               else
                  call moreio(0,nout,0,b,nb,ip)
                  ip=0
               endif
            endif
         enddo
         call asend(nout,0)
      endif
   enddo
   math=matd

   !--print cross sections in columns.
   nmtend=nmt1
   if (nmtend.gt.4) nmtend=4
   ic=0
   do i=1,nmt1
      matp(i)=matd
      if (mats(i).ne.0) then
         ic=ic+1
         matp(i)=mats(i)
      endif
   enddo
   if (ic.eq.0) write(nsyso,'(/&
     &'' table of multigroup cross sections''//&
     &'' group   lower       group     cross section''/&
     &''  no.    energy      flux  '',4x,4(a2,i3,7x))')&
     (hmt,mts(i),i=1,nmtend)
   if (ic.gt.0) write(nsyso,'(/&
     &'' table of multigroup cross sections''//&
     &'' group   lower       group     cross section''/&
     &''  no.    energy      flux  '',4x,4(i4,''/'',i3,4x))')&
     (matp(i),mts(i),i=1,nmtend)
   nline=2*nmtend
   write(nsyso,'(&
     &'' -----   ------      ----- '',4x,4(2a5,2x))')&
     ('-----',i=1,nline)
   ! (DLA, IAEA, 1 Dec 2026)
   if (mfcov.eq.31) write(nsyso,'('' (mfcov=31: the'',&
     &'' flux column is sigma_f*phi, the weight of nu-bar)'')')
   do ig=1,ngn
      do ia=1,nmtend
         c(ia)=csig(ig,ia)
      enddo
      write(nsyso,'(i5,1p,6e12.4)')&
        ig,egn(ig),cflx(ig),(c(i),i=1,nmtend)
   enddo
   go to 510
  460 continue
   if (ic.eq.0) write(nsyso,'(/&
     &'' group cross section''/''  no.  '',6(a2,i3,7x))')&
     (hmt,mts(i),i=nmtst,nmtend)
   if (ic.gt.0) write(nsyso,'(/&
     &'' group cross section''/&
     &''  no.  '',6(i4,''/'',i3,4x))')&
     (matp(i),mts(i),i=nmtst,nmtend)
   nline=2*(nmtend-nmtst+1)
   write(nsyso,'('' ----- '',6(2a5,2x))') ('-----',i=1,nline)
   do ig=1,ngn
      izero=0
      do ia=1,ndiff
         c(ia)=csig(ig,ia-1+nmtst)
         if (c(ia).ne.0.) izero=1
      enddo
      if (izero.ne.0) then
         write(nsyso,'(i5,1p,6e12.4)') ig,(c(i),i=1,ndiff)
      endif
   enddo
  510 continue
   if (nmt1.eq.nmtend) go to 550
   nmtst=nmtend+1
   ndiff=nmt1-nmtst+1
   if (ndiff.gt.6) ndiff=6
   nmtend=nmtst+ndiff-1
   go to 460
  550 continue
   if (nout.ne.0) call afend(nout,0)
   if (nlump.ne.0) then
      deallocate(lmt)
      deallocate(lump)
   endif
   deallocate(sg)
   return
   end subroutine sigc

   subroutine resprp(nwscr,cflx,scr,ncg)
   !--------------------------------------------------------------------
   ! Prepare tables containing the resonance-parameter contributions
   ! to coarse-group covariances.
   !--------------------------------------------------------------------
   use util ! provides repoz,error,mess
   use endf ! provides endf routines and variables
   use physics ! provides amassn,amu,hbar,ev,pi
   ! externals
   integer::nwscr,ncg
   real(kr)::cflx(ncg),scr(*)
   ! internals
   integer::nb,nw,ig,is,ner,nro,ie
   integer::nl,l,nrs,iloc,nr,i,idis,j,id,jd,igmin,igmax
   integer::igu,iscr01,nj0,njs,njs6,nj1,jscr,lord
   real(kr)::cwaven,awri,xk,x2,er,aw,d,cc,e1,e2,em
   real(kr)::aj,gt,rgt,gn,gg,gf,gx,enext,wt,g,c,sf,se,sg,corr,test
   real(kr)::emid,f,gno,gnox,phi1,phi2,rgn,rho,rhoc
   integer,parameter::nparmx=60
   integer,parameter::igumax=20
   real(kr)::us(3,nparmx,igumax)
   real(kr)::rcov(nparmx,igumax)
   character(60)::strng1,strng2
   real(kr)::s(3,5),cov(5,5)
   real(kr),parameter::r1=0.123e0_kr
   real(kr),parameter::r2=0.333333333e0_kr
   real(kr),parameter::r3=0.08e0_kr
   real(kr),parameter::zero=0
   cwaven=sqrt(2*amassn*amu*ev)*1.e-12_kr/hbar

   nresg=0
   ifresr=0
   ifunrs=0
   if (mfcov.ne.33.and.mfcov.ne.34) return
   if (mf32.eq.0) return
   igmin=0
   igmax=0
   gno=0

   !--initialize
   call repoz(nendf)
   call tpidio(nendf,0,0,scr,nb,nw)
   do ig=1,ngn
      cff(ig)=0
      cfg(ig)=0
      cgg(ig)=0
      cef(ig)=0
      ceg(ig)=0
      cee(ig)=0
      ctt(ig)=0
      uff(ig)=0
      ufg(ig)=0
      ugg(ig)=0
      uee(ig)=0
   enddo
   call findf(matd,32,151,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   nis=n1h

   !--loop over isotopes
   do 110 is=1,nis
   call contio(nendf,0,0,scr,nb,nw)
   abn=c2h
   ner=n1h
   ! modified (DLA, IAEA, 30 Nov 2026): NER is N1 of the mf32 isotope
   ! record [ZAI ABN 0 LFW NER 0] in ENDF-6 too (it was taken from N2)
   do 115 ie=1,ner
   call contio(nendf,0,0,scr,nb,nw)
   lru=l1h
   lrf=l2h
   if (lru.eq.1.and.lrf.ge.1.and.lrf.le.2) go to 116
   if (lru.eq.2.and.lrf.ge.1.and.lrf.le.2) go to 116
      write(strng2,'(''lrf='',i4,''  lru='',i4)') lrf,lru
      call error('resprp',&
        'illegal or unrecognized data structure in mf32',strng2)
  116 continue
   if (lru.eq.1.and.lrf.eq.1) call mess('resprp',&
     'for resolved resonance of single level breit-wigner,',&
     'contributions to total and elastic was not coded.')
   if (lru.ne.1) then
      write(strng2,'(''lru='',i4)') lru
      call error('resprp',&
        'illegal or unrecognized data structure in mf32',strng2)
      mf32=0
   endif
   if (lrf.ne.1.and.lrf.ne.2) then
      write(strng2,'(''lrf='',i4)') lrf
      call error('resprp',&
        'illegal or unrecognized data structure in mf32',strng2)
      mf32=0
   endif
   nro=n1h
   if (nro.ne.0) then
      write(strng2,'(''nro='',i4)') nro
      call error('resprp',&
        'illegal or unrecognized data structure in mf32',strng2)
      mf32=0
   endif
   naps=n2h
   call contio(nendf,0,0,scr,nb,nw)
   spi=c1h
   spifac=1/(2*spi+1)
   ap=c2h
   lcomp=l2h
   if (lcomp.ne.0) then
      write(strng2,'(''lcomp='',i4)') lcomp
      call error('resprp',&
        'illegal or unrecognized data structure in mf32',strng2)
      mf32=0
   endif
   nls=n1h
   if (lru.eq.2) go to 120

   !--resolved resonance parameters

   !--process all resonance parameters for this isotope
   do nl=1,nls
      ! read parameters for this l-value
      call listio(nendf,0,0,scr,nb,nw)
      l=1
      do while (nb.ne.0)
         l=l+nw
         call moreio(nendf,0,0,scr(l),nb,nw)
         if ((l+nw-1).gt.nwscr)&
           call error('resprp','storage exceeded.',' ')
      enddo
      awri=scr(1)
      l=nint(scr(3))
      nrs=nint(scr(6))
      xk=cwaven*awri/(awri+1)
      x2=2*(pi/xk)**2
      aw=amassn*awri
         ra=r1*aw**r2+r3
      if (naps.eq.1) ra=ap
      iloc=7

      !--loop over resonances
      do nr=1,nrs
         er=scr(iloc)
         aj=scr(iloc+1)
         gt=scr(iloc+2)
         rgt=1/gt
         gn=scr(iloc+3)
         gg=scr(iloc+4)
         gf=scr(iloc+5)

         !--index energy group
         if (er.ge.egn(1)) then
            if (er.ge.egn(ngn+1)) exit
            do i=1,ngn
               ig=i
               if (er.lt.egn(i+1)) exit
            enddo

            !--calculate fission and capture covariances in group ig
            !--due to this resonance
            if (ig.gt.nresg) nresg=ig
            if (iwt.ne.0) then
               ! retrieve user's weight function at er
               lord=0
               call egtwtf(er,enext,idis,lord,wt)
            else
               ! if weight function is unavailable, flat weight the resonance
               wt=cflx(ig)/(egn(ig+1)-egn(ig))
            endif
            g=(2*aj+1)*spifac/2
            c=abn*wt*x2*g/er

            !--estimate fission and capture cross section contributions
            !--from this resonance
            sf=c*gn*gf*rgt
            sg=c*gn*gg*rgt
            se=c*gn*gn*rgt

            !--calculate sensitivity of sf, sg, and se to resonance parameters
            s(1,1)=-sf/er
            s(2,1)=-sg/er
            s(3,1)=-se/er
            s(1,2)=sf*(1/gn-rgt)
            s(2,2)=sg*(1/gn-rgt)
            s(3,2)=se*(1/gn-rgt)
            s(1,3)=-sf*rgt
            s(2,3)=sg*(1/gg-rgt)
            s(3,3)=-se*rgt
            s(1,4)=0
            if (gf.gt.zero) s(1,4)=sf*(1/gf-rgt)
            s(2,4)=-sg*rgt
            s(3,4)=-se*rgt
            s(1,5)=2*sf/(2*aj+1)
            s(2,5)=2*sg/(2*aj+1)
            s(3,5)=2*se/(2*aj+1)

            !--retrieve resonance parameter covariances from the list record
            do i=1,5
               do j=1,5
                  cov(i,j)=0
               enddo
            enddo
            iloc=iloc+6
            cov(1,1)=scr(iloc)
            do i=2,5
               do j=2,i
                  iloc=iloc+1
                  cov(i,j)=scr(iloc)
                  cov(j,i)=scr(iloc)
               enddo
            enddo

            !--check covariance matrix for validity
            if (iverf.ge.6) then
               do i=1,5
                  id=i
                  jd=5
                  if (cov(i,5).ne.zero) then
                     write(strng2,'(''res parameters '',i1,'' and '',i1,&
                       &'' at er='',1p,e12.4)') id,jd,er
                     call error('resprp','bad covariance data for',strng2)
                  endif
               enddo
            endif
            do i=1,5
               id=i
               jd=i
               if (cov(i,i).lt.zero) then
                  write(strng2,'(''res parameters '',i1,'' and '',i1,&
                    &'' at er='',1p,e12.4)') id,jd,er
                  call error('resprp','bad covariance data for',strng2)
               endif
            enddo
            do i=1,5
               id=i
               do j=1,5
                  jd=j
                  if (cov(i,i).le.zero.or.cov(j,j).le.zero) then
                     if (cov(i,j).ne.zero) then
                        write(strng2,'(''res parameters '',i1,&
                          &'' and '',i1,'' at er='',1p,e12.4)')&
                          id,jd,er
                        call error('resprp','bad covariance data for',strng2)
                     endif
                  else
                     corr=cov(i,j)/sqrt(cov(i,i)*cov(j,j))
                     test=1
                     test=test+test/10000
                     if (abs(corr).ge.test) then
                        test=2
                        if (abs(corr).gt.test) then
                           write(strng2,'(''res parameters '',i1,&
                             &'' and '',i1,'' at er='',1p,e12.4)')&
                             id,jd,er
                           call error('resprp',&
                             'bad covariance data for',strng2)
                        endif
                        write(strng1,'(''correlation coeff='',f8.4)') corr
                        write(strng2,&
                          '(''for res parameters '',i1,'' and '',i1,&
                          &''at er='',1p,e12.4)')&
                          i,j,er
                        call mess('resprp',strng1,strng2)
                     endif
                  endif
               enddo
            enddo

            !--calculate cross section covariances by propagation of errors
            do i=1,5
               do j=1,5
                  cff(ig)=cff(ig)+s(1,i)*s(1,j)*cov(i,j)
                  cfg(ig)=cfg(ig)+s(1,i)*s(2,j)*cov(i,j)
                  cgg(ig)=cgg(ig)+s(2,i)*s(2,j)*cov(i,j)
                  cef(ig)=cef(ig)+s(1,i)*s(3,j)*cov(i,j)
                  ceg(ig)=ceg(ig)+s(2,i)*s(3,j)*cov(i,j)
                  cee(ig)=cee(ig)+s(3,i)*s(3,j)*cov(i,j)
               enddo
            enddo
            ctt(ig)=cee(ig)+cff(ig)+cgg(ig)
            iloc=iloc+16
         else
            iloc=iloc+2
         endif
      enddo
   enddo
   ifresr=1
   go to 115

   !--unresolved average Breit-Wigner resonance parameters
  120 continue
   emid=exp(log(elr*ehr)/2)
   do 410 i=1,ngn
      igmin=i
      if (elr.lt.egn(i+1)) go to 411
  410 continue
    write(strng2,'(''el='',1pe12.5)') elr
    call error('resprp','unresolved energy range was illegal.',strng2)
  411 continue
    do 412 i=igmin,ngn
       igmax=i
       if (ehr.lt.egn(i+1)) go to 413
  412 continue
    write(strng2,'(''eh='',1pe12.5)') ehr
    call error('resprp','unresolved energy range was illegal.',strng2)
  413 continue
   if (igmax.gt.nresg) nresg=igmax

   !--read resonance parameters for each l-value
   iscr01=1
   do nl=1,nls
      call listio(nendf,0,0,scr(iscr01),nb,nw)
      do
         iscr01=iscr01+nw
         if (nb.eq.0) exit
         call moreio(nendf,0,0,scr(iscr01),nb,nw)
         if ((iscr01+nw).gt.nwscr) then
            write(strng2,'(''require='',i8,''  supply='',i8,&
              &'' for nwds given in s.covout'')') iscr01+nw-1,nwscr
            call error('resprp','storage exceeded (lru=2).',strng2)
         endif
      enddo
   enddo

   !--read relative covariance from list record
   call listio(nendf,0,0,scr(iscr01),nb,nw)
   l=iscr01
   do
      if (nb.eq.0) exit
      l=l+nw
      call moreio(nendf,0,0,scr(l),nb,nw)
      if ((l+nw-iscr01).gt.nwscr) then
         write(strng2,'(''require='',i8,''  supply='',i8,&
           &'' for nwds given in s.covout'')') l+nw-iscr01,nwscr
         call error('resprp','storage exceeded (lru=2).',strng2)
      endif
   enddo

   !--retrieve relative covariance
   mpar=nint(scr(iscr01+2))
   nw=nint(scr(iscr01+4))
   npar=nint(scr(iscr01+5))
   if (mpar.lt.3.or.mpar.gt.5) then
      write(strng1,'(''mpar='',i2,'' was not coded.'')') mpar
      call error('resprp',strng1,' ')
   endif
   if (npar.gt.nparmx) then
      write(strng2,'(''npar='',i5,''  maximum='',i5)') npar,nparmx
      call error('resprp','storage exceeded for rel.covariance.',strng2)
   endif
   iloc=iscr01+5
   do i=1,npar
      do j=i,npar
         iloc=iloc+1
         rcov(i,j)=scr(iloc)
         rcov(j,i)=scr(iloc)
      enddo
   enddo

   !--check covariance matrix for validity
   do i=1,npar
      id=i
      jd=i
      if (rcov(i,i).lt.zero) then
         write(strng2,'(''res parameters '',i1,'' and '',i1)') id,jd
         call error('resprp','bad rel.covariance data for',strng2)
      endif
   enddo

   !--loop over l-state
   jscr=1
   nj0=0
   do nl=1,nls
      awri=scr(jscr)
      l=nint(scr(jscr+2))
      njs6=nint(scr(jscr+4))
      njs=nint(scr(jscr+5))
      xk=cwaven*awri/(awri+1)
      x2=2*(pi/xk)**2
      aw=amassn*awri
      ra=r1*aw**r2+r3
      if (naps.eq.1) ra=ap
      iloc=jscr+6

      !--loop over j-states
      do nj=1,njs
         d=scr(iloc)
         aj=scr(iloc+1)
         gnox=scr(iloc+2)
         gg=scr(iloc+3)
         gf=scr(iloc+4)
         gx=scr(iloc+5)
         iloc=iloc+6
         nj0=nj0+1
         nj1=mpar*(nj0-1)
         g=(2*aj+1)*spifac/2
         cc=abn*g*x2/d

         !--loop over groups
         do ig=igmin,igmax
            e1=egn(ig)
            e2=egn(ig+1)
            if (ig.eq.igmin.and.ig.eq.igmax) then
               f=(ehr-elr)/(egn(ig+1)-egn(ig))
               e1=elr
               e2=ehr
            else if (ig.eq.igmin) then
               f=(egn(ig+1)-elr)/(egn(ig+1)-egn(ig))
               e1=elr
            else if (ig.eq.igmax) then
               f=(ehr-egn(ig))/(egn(ig+1)-egn(ig))
               e2=ehr
            else
               f=1
            endif
            em=(e2+e1)/2
            if (iwt.eq.0) then
               wt=cflx(ig)/emid
            else
               lord=0
               call egtwtf(em,enext,idis,lord,wt)
            endif
            wt=wt*f
            rhoc=xk*sqrt(e1)*ap
            call efacphi(l,rhoc,phi1)
            rhoc=xk*sqrt(e2)*ap
            call efacphi(l,rhoc,phi2)

            !--correction of penetrability for reduced neutron width
            !--gno only gets initialised for l=0,1,2
            if (l.eq.0) then
               gno=gnox*sqrt(em)
            else if (l.eq.1) then
               rho=xk*sqrt(em)*ra
               gno=gnox*rho**2/(1+rho**2)*sqrt(em)
            else if (l.eq.2) then
               rho=xk*sqrt(em)*ra
               gno=gnox*rho**4/(9+3*rho**2+rho**4)*sqrt(em)
            endif
            gt=gno+gg+gf+gx
            rgn=1/gno
            rgt=1/gt
            c=cc*gno/gt/emid

            !--estimate cross section contributions
            sf=c*wt*gf
            sg=c*wt*gg
            se=c*wt*gno

            !--calculate sensitivity, s(i,j)
            !--i=1/2/3=fission/capture/elastic
            !--j=1/2/3/4/5=d/gn/gf/gg/gx
            igu=ig-igmin+1
            if (igu.gt.igumax) then
               write(strng2,'(''igu='',i5,''  maximum='',i5)') igu,igumax
               call error('resprp',&
                'storage exceeded for sensitivities.',strng2)
            endif
            us(1,nj1+1,igu)=-sf/d
            us(2,nj1+1,igu)=-sg/d
            us(3,nj1+1,igu)=-se/d
            if (mpar.eq.1) cycle
            us(1,nj1+2,igu)=sf*(rgn-rgt)
            us(2,nj1+2,igu)=sg*(rgn-rgt)
            us(3,nj1+2,igu)=se*(2*rgn-rgt)
            if (mpar.eq.2) cycle
            us(1,nj1+3,igu)=-sf*rgt
            us(2,nj1+3,igu)=sg*(1/gg-rgt)
            us(3,nj1+3,igu)=-se*rgt
            if (mpar.eq.3) cycle
            if (mpar.eq.4.and.lfw.eq.0) then
               us(1,nj1+4,igu)=-sf*rgt
               us(2,nj1+4,igu)=-sg*rgt
               us(3,nj1+4,igu)=-se*rgt
               cycle
            endif
            us(1,nj1+4,igu)=0
            if (gf.gt.zero) us(1,nj1+4,igu)=sf*(1/gf-rgt)
            us(2,nj1+4,igu)=-sg*rgt
            us(3,nj1+4,igu)=-se*rgt
            if (mpar.eq.4) cycle
            us(1,nj1+5,igu)=-sf*rgt
            us(2,nj1+5,igu)=-sg*rgt
            us(3,nj1+5,igu)=-se*rgt
         enddo
      enddo
      jscr=jscr+njs6+6
   enddo

   !--calculate relative covariance cross sections
   do ig=igmin,igmax
      igu=ig-igmin+1
      do i=1,npar
         do j=1,npar
            uff(ig)=uff(ig)+us(1,i,igu)*us(1,j,igu)*rcov(i,j)
            ufg(ig)=ufg(ig)+us(1,i,igu)*us(2,j,igu)*rcov(i,j)
            ugg(ig)=ugg(ig)+us(2,i,igu)*us(2,j,igu)*rcov(i,j)
            uee(ig)=uee(ig)+us(3,i,igu)*us(3,j,igu)*rcov(i,j)
         enddo
      enddo
   enddo
   ifunrs=1

   !--finished with this material
  115 continue
  110 continue
   return
   end subroutine resprp

   subroutine rescon(ix,ixp,csig,cova,izero,ncg,ncm)
   !--------------------------------------------------------------------
   ! Add the contributions from File 32 (see subroutines resprx and
   ! rpxsamm) to the covariance previously calculated from File 33
   ! for this range of coarse groups.  cova(igp,ig) is the covariance
   ! of group ig of mts(ix) with group igp of mts(ixp).
   !
   ! Rewritten (DLA, IAEA, 30 Nov 2026):
   ! - resolved range, errorj method: the total/partial terms (1,2),
   !   (1,18) and (1,102) are added (cee+cef+ceg, cef+cff+cfg and
   !   ceg+cfg+cgg); mt1 got only ctt in (1,1), so the mf32 part of
   !   cov(mt1,partial) was missing.
   ! - resolved range, sammy method: crr(ig,ig2,ix,ixp) is the
   !   covariance of group ig of mts(ix) with group ig2 of mts(ixp) and
   !   is added to cova(ig2,ig) (it was added transposed).
   ! - unresolved range (rpxunr): one block for both methods, with the
   !   same total/partial terms (it was skipped with the sammy method,
   !   so the unresolved mf32 covariance was lost).
   ! - the irespr=0 conversion of the unresolved arrays is removed:
   !   irespr=0 is replaced by irespr=1 (see errorr) and the arrays of
   !   rpxunr are absolute.
   ! - no mf32 contribution to cross-material matrices.
   !--------------------------------------------------------------------
   ! externals
   integer::ix,ixp,izero,ncg,ncm
   real(kr)::csig(ncg,ncm),cova(ncg,ncg)
   ! internals
   integer::itp,ig,ig2
   real(kr),parameter::zero=0

   if (mats(ixp).ne.0) go to 2000
   itp=0
   if (mts(ix).eq.18.and.mts(ixp).eq.18) itp=1
   if (mts(ix).eq.18.and.mts(ixp).eq.102) itp=2
   if (mts(ix).eq.102.and.mts(ixp).eq.102) itp=3
   if (mts(ix).eq.2.and.mts(ixp).eq.2) itp=4
   if (mts(ix).eq.2.and.mts(ixp).eq.18) itp=5
   if (mts(ix).eq.2.and.mts(ixp).eq.102) itp=6
   if (mts(ix).eq.1.and.mts(ixp).eq.1) itp=7
   if (mts(ix).eq.1.and.mts(ixp).eq.2) itp=8
   if (mts(ix).eq.1.and.mts(ixp).eq.18) itp=9
   if (mts(ix).eq.1.and.mts(ixp).eq.102) itp=10

   !--resolved range
   if (nmtres.gt.0) then
      ! sammy method: all the reactions (derived ones through akxy)
      if (ix.le.size(crr,3).and.ixp.le.size(crr,4)) then
         do ig=1,ngn
            do ig2=1,ngn
               cova(ig2,ig)=cova(ig2,ig)+crr(ig,ig2,ix,ixp)
            enddo
         enddo
      endif
   else if (ifresr.ne.0.and.itp.ne.0) then
      ! errorj method
      do ig=1,ngn
         do ig2=1,ngn
            cova(ig2,ig)=cova(ig2,ig)+&
              rcpair(itp,ig,ig2,cee,cff,cgg,ctt,cef,ceg,cfg)
         enddo
      enddo
   endif

   !--unresolved range (both methods)
   if (ifunrs.ne.0.and.itp.ne.0) then
      do ig=1,ngn
         do ig2=1,ngn
            cova(ig2,ig)=cova(ig2,ig)+&
              rcpair(itp,ig,ig2,uee,uff,ugg,utt,uef,ueg,ufg)
         enddo
      enddo
   endif

   !--check for nonzero array
 2000 continue
   do ig=1,ngn
      if (cova(ig,ig).ne.zero) izero=1
      if (izero.eq.1) exit
   enddo

   !--finished
   return
   end subroutine rescon

   real(kr) function rcpair(itp,ig,ig2,see,sff,sgg,stt,sef,seg,sfg)
   !--------------------------------------------------------------------
   ! Element (ig,ig2) of the mf32 covariance of the reaction pair itp
   ! (see rescon): covariance of group ig of the first reaction with
   ! group ig2 of the second one.  see, sff, sgg and stt (elastic,
   ! fission, capture, total) are symmetric, stored as the upper
   ! triangle row by row; sef, seg and sfg are full ngn*ngn arrays,
   ! sef((i-1)*ngn+j) = cov(elastic group i, fission group j), etc.
   ! In the resonance ranges total = elastic + fission + capture.
   ! (DLA, IAEA, 30 Nov 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::itp,ig,ig2
   real(kr)::see(*),sff(*),sgg(*),stt(*),sef(*),seg(*),sfg(*)

   select case(itp)
   case(1)  ! fission/fission
      rcpair=sff(isym(ig,ig2))
   case(2)  ! fission/capture
      rcpair=sfg((ig-1)*ngn+ig2)
   case(3)  ! capture/capture
      rcpair=sgg(isym(ig,ig2))
   case(4)  ! elastic/elastic
      rcpair=see(isym(ig,ig2))
   case(5)  ! elastic/fission
      rcpair=sef((ig-1)*ngn+ig2)
   case(6)  ! elastic/capture
      rcpair=seg((ig-1)*ngn+ig2)
   case(7)  ! total/total
      rcpair=stt(isym(ig,ig2))
   case(8)  ! total/elastic
      rcpair=see(isym(ig,ig2))+sef((ig2-1)*ngn+ig)+seg((ig2-1)*ngn+ig)
   case(9)  ! total/fission
      rcpair=sef((ig-1)*ngn+ig2)+sff(isym(ig,ig2))+sfg((ig2-1)*ngn+ig)
   case(10) ! total/capture
      rcpair=seg((ig-1)*ngn+ig2)+sfg((ig-1)*ngn+ig2)+sgg(isym(ig,ig2))
   case default
      rcpair=0
   end select
   return
   end function rcpair

   integer function isym(i,j)
   !--------------------------------------------------------------------
   ! Index of element (i,j) of a symmetric ngn*ngn matrix stored as its
   ! upper triangle row by row (DLA, IAEA, 30 Nov 2026).
   !--------------------------------------------------------------------
   integer::i,j,i1,j1
   i1=min(i,j)
   j1=max(i,j)
   isym=(i1-1)*ngn-(i1-1)*(i1-2)/2+j1-i1+1
   return
   end function isym

   subroutine sf31(isf)
   !--------------------------------------------------------------------
   ! mfcov=31: spontaneous fission (ENDF-102 31.1-31.2, sub-library of
   ! radioactive decay): nu-bar has no energy dependence (polynomial of
   ! order zero) and the ni-type sub-subsections are lists
   ! (0,0,0,lb,2,1/(0.0,f)), lb=0 (absolute) or 1 (relative).  Detected
   ! by nsub (mf1/451) = 4 or 5, or by ne=1 in an ni-type list.  The
   ! nu-bar values and their standard deviations (and the nc-type and
   ! cross terms) are printed; isf=1, no multigroup processing
   ! (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides repoz,error
   use endf ! provides endf routines and variables
   ! externals
   integer::isf
   ! internals
   integer::nb,nw,nsub,nl,nc,ni,k,n,lb,ne,mt1,mat1,lnu,mtx,lty,ifnd
   real(kr)::f,v
   real(kr),dimension(:),allocatable::a
   real(kr)::nu0(3)
   integer::mtn(3)=(/452,455,456/)
   real(kr),parameter::zero=0

   isf=0
   allocate(a(2*npage+50))
   call repoz(nendf)
   call findf(matd,1,451,nendf)
   call contio(nendf,0,0,a,nb,nw)
   nsub=0
   if (iverf.ge.6) then
      call contio(nendf,0,0,a,nb,nw)
      call contio(nendf,0,0,a,nb,nw)
      nsub=n1h
   endif
   if (nsub.eq.4.or.nsub.eq.5) isf=1
   ! ne=1 lists in mf31
   call fnd(31,0,ifnd)
   if (ifnd.eq.1.and.isf.eq.0) then
      nl=n2h
      do k=1,nl
         call contio(nendf,0,0,a,nb,nw)
         nc=n1h
         ni=n2h
         do n=1,nc
            call contio(nendf,0,0,a,nb,nw)
            call listio(nendf,0,0,a,nb,nw)
            do while (nb.ne.0)
               call moreio(nendf,0,0,a,nb,nw)
            enddo
         enddo
         do n=1,ni
            call listio(nendf,0,0,a,nb,nw)
            if (n2h.eq.1.and.l2h.le.1) isf=1
            do while (nb.ne.0)
               call moreio(nendf,0,0,a,nb,nw)
            enddo
         enddo
      enddo
   endif
   if (isf.eq.0) then
      deallocate(a)
      return
   endif

   !--nu-bar values (mf1, polynomial c0 or first table value)
   do k=1,3
      nu0(k)=0
      call fnd(1,mtn(k),ifnd)
      if (ifnd.eq.0) cycle
      lnu=l2h
      if (mtn(k).eq.455) then
         call listio(nendf,0,0,a,nb,nw)
         do while (nb.ne.0)
            call moreio(nendf,0,0,a,nb,nw)
         enddo
      endif
      if (lnu.eq.1) then
         call listio(nendf,0,0,a,nb,nw)
         nu0(k)=a(7)
      else
         call tab1io(nendf,0,0,a,nb,nw)
         nu0(k)=a(8+2*n1h)
      endif
   enddo
   write(nsyso,'(/'' mfcov=31, spontaneous fission (nsub='',i2,&
     &''): nu-bar and covariance components (no energy dependence)'')')&
     nsub
   write(nsyso,'('' nu-bar (mf1): mt452'',1p,e13.5,'', mt455'',e13.5,&
     &'', mt456'',e13.5)') nu0

   !--mf31 sub-subsections
   call fnd(31,0,ifnd)
   do while (ifnd.eq.1)
      if (math.ne.matd.or.mfh.ne.31) exit
      if (mth.eq.0) then
         call contio(nendf,0,0,a,nb,nw)
         cycle
      endif
      mtx=mth
      nl=n2h
      do k=1,nl
         call contio(nendf,0,0,a,nb,nw)
         mat1=l1h
         mt1=l2h
         nc=n1h
         ni=n2h
         do n=1,nc
            call contio(nendf,0,0,a,nb,nw)
            lty=l2h
            call listio(nendf,0,0,a,nb,nw)
            write(nsyso,'('' mt'',i4,'' with mt1'',i4,'': nc-type, lty='',&
              &i2,'' (derived)'')') mtx,mt1,lty
            do while (nb.ne.0)
               call moreio(nendf,0,0,a,nb,nw)
            enddo
         enddo
         do n=1,ni
            call listio(nendf,0,0,a,nb,nw)
            lb=l2h
            ne=n2h
            f=a(8)
            v=nu0(1)
            if (mtx.eq.455) v=nu0(2)
            if (mtx.eq.456) v=nu0(3)
            if (mat1.ne.0.and.mat1.ne.matd) then
               write(nsyso,'('' mt'',i4,'' with mat1'',i5,'' mt1'',i4,&
                 &'': lb='',i2,'', f='',1p,e12.5)') mtx,mat1,mt1,lb,f
            else if (mt1.ne.mtx) then
               write(nsyso,'('' mt'',i4,'' with mt1'',i4,'': lb='',i2,&
                 &'', covariance component f='',1p,e12.5)') mtx,mt1,lb,f
            else if (lb.eq.1.and.f.ge.zero) then
               write(nsyso,'('' mt'',i4,'': lb=1, relative variance'',&
                 &1p,e12.5,'', relative sd'',0p,f9.5,'' %'')')&
                 mtx,f,100*sqrt(f)
            else if (lb.eq.0.and.f.ge.zero.and.v.gt.zero) then
               write(nsyso,'('' mt'',i4,'': lb=0, absolute variance'',&
                 &1p,e12.5,'', relative sd'',0p,f9.5,'' %'')')&
                 mtx,f,100*sqrt(f)/v
            else
               write(nsyso,'('' mt'',i4,'': lb='',i2,'', f='',1p,e12.5,&
                 &'' (negative variance, evaluation issue)'')') mtx,lb,f
            endif
            if (ne.ne.1) write(nsyso,'('' (ne='',i4,'' energies: only the'',&
              &'' first value printed)'')') ne
            do while (nb.ne.0)
               call moreio(nendf,0,0,a,nb,nw)
            enddo
         enddo
      enddo
      ! send, then the next head (or fend)
      call contio(nendf,0,0,a,nb,nw)
      call contio(nendf,0,0,a,nb,nw)
   enddo
   deallocate(a)
   return

   contains

   subroutine fnd(mf,mt,ifound)
   ! position nendf after the head record of (matd,mf,mt) (mt=0: the
   ! first section of mf); ifound=0 if absent (findf stops)
   integer::mf,mt,ifound
   ifound=0
   call repoz(nendf)
   call tpidio(nendf,0,0,a,nb,nw)
   do
      call contio(nendf,0,0,a,nb,nw)
      if (math.eq.-1) return
      if (math.eq.matd.and.mfh.eq.mf.and.mth.gt.0.and.&
        (mt.eq.0.or.mth.eq.mt)) exit
      if (math.ne.0.and.mfh.ne.0.and.mth.ne.0) call tosend(nendf,0,0,a)
   enddo
   ifound=1
   end subroutine fnd

   end subroutine sf31

   subroutine chk31g(nt,mtmiss)
   !--------------------------------------------------------------------
   ! mfcov=31: check that the gendf tape nt has an mf3 section for each
   ! nu-bar mt of mf31 (iga); mtmiss = the first missing one, 0 if all
   ! are there (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::nt,mtmiss
   ! internals
   integer::nb,nw,i,j,nfound
   integer::found(100)
   real(kr),dimension(:),allocatable::b

   allocate(b(npage+50))
   nfound=0
   call repoz(nt)
   call tpidio(nt,0,0,b,nb,nw)
   do
      call contio(nt,0,0,b,nb,nw)
      if (math.eq.-1) exit
      if (math.eq.0.or.mfh.eq.0.or.mth.eq.0) cycle
      if (math.eq.matd.and.mfh.eq.3.and.nfound.lt.100) then
         nfound=nfound+1
         found(nfound)=mth
      endif
      call tosend(nt,0,0,b)
   enddo
   call repoz(nt)
   mtmiss=0
   do i=1,nga
      if (iga(i).ne.452.and.iga(i).ne.455.and.iga(i).ne.456) cycle
      do j=1,nfound
         if (found(j).eq.iga(i)) exit
      enddo
      if (j.gt.nfound) then
         mtmiss=iga(i)
         exit
      endif
   enddo
   deallocate(b)
   return
   end subroutine chk31g

   subroutine nu31(mtd,v)
   !--------------------------------------------------------------------
   ! mfcov=31 with gendf and pendf tapes: union-group nu-bar of mtd from
   ! mf1 and the pendf sigma_f (nuint), so that the covariance follows
   ! nu-bar inside the gendf groups (the gendf nu-bar is flat there);
   ! the group nu-bar (mean) stays the gendf one (DLA, IAEA, 1 Dec 2026).
   !--------------------------------------------------------------------
   ! externals
   integer::mtd
   real(kr)::v(*)
   ! internals
   integer::j,k
   k=1
   if (mtd.eq.455) k=2
   if (mtd.eq.456) k=3
   do j=1,nunion
      v(j)=0
      if (sfp31(j).ne.0) v(j)=vnu31(j,k)/sfp31(j)
   enddo
   return
   end subroutine nu31

   subroutine nugrp(mtd,mprint)
   !--------------------------------------------------------------------
   ! mfcov=31 without gendf tape (DLA, IAEA, 1 Dec 2026): union-group
   ! flux, nu-bar and sigma_f of mtd from mf1 and the pendf tape
   ! (nuint), written on the union tape ngout (-10) as the colaps
   ! records of a nu-bar section (flux, nu, sigma_f).
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   ! externals
   integer::mtd,mprint
   ! internals
   integer::j,nb,nw
   real(kr)::b(9)
   real(kr),dimension(:),allocatable::fl,sf,vn
   real(kr),parameter::zero=0

   allocate(fl(nunion),sf(nunion),vn(nunion))
   call nuint(mtd,fl,sf,vn)
   math=matd
   mfh=3
   mth=mtd
   b(1)=za
   b(2)=awr
   b(3)=1
   b(4)=1
   b(5)=0
   b(6)=nunion
   call contio(0,ngout,0,b,nb,nw)
   if (mprint.ne.0) write(nsyso,'(/'' nu-bar mt'',i3,'' from mf1 and'',&
     &'' the pendf sigma_f (no gendf tape)''/&
     &''  group  lower energy        flux       nu-bar      sigma_f'')') mtd
   do j=1,nunion
      b(1)=tempin
      b(2)=0
      b(3)=3
      b(4)=1
      b(5)=3
      b(6)=j
      b(7)=fl(j)
      b(8)=0
      b(9)=0
      if (sf(j).ne.zero) b(8)=vn(j)/sf(j)
      if (fl(j).ne.zero) b(9)=sf(j)/fl(j)
      nw=9
      call listio(0,ngout,0,b,nb,nw)
      if (mprint.ne.0) write(nsyso,'(i6,1p,4e13.5)') j,un(j),b(7),b(8),b(9)
   enddo
   call asend(ngout,0)
   deallocate(fl,sf,vn)
   return
   end subroutine nugrp

   subroutine nuint(mtd,flu,sfu,vnu2)
   !--------------------------------------------------------------------
   ! mfcov=31 (DLA, IAEA, 1 Dec 2026): union-group integrals for the
   ! nu-bar of mtd (452, 455 or 456), from mf1 (lnu=1 polynomial or
   ! lnu=2 table; mt455 with its decay-constant records skipped) and
   ! the fission cross section (mt18) of the pendf tape at tempin:
   !   flu = int phi dE, sfu = int sigma_f phi dE,
   !   vnu2 = int nu sigma_f phi dE   (nu-bar = vnu2/sfu, as groupr).
   ! Panels between the pendf points, the mf1 energies and the steps
   ! of the weight function, 4-point gauss-legendre in each.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides error,repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::mtd
   real(kr)::flu(nunion),sfu(nunion),vnu2(nunion)
   ! internals
   integer::nb,nw,idone,ldg,lnu,nc,i,j,k,ks,kn,ir,irn,law,nes,nrs,nen,nrn
   integer::idis,ne,ip,ipn
   real(kr)::x,e,en,ef,ulo,uhi,wk,s,v,phi,wtf,fl,sf,vn
   real(kr)::xg(4),wg(4),cpol(20),b(9)
   integer,dimension(:),allocatable::nbs,jns,nbn,jnn
   real(kr),dimension(:),allocatable::es,ss,enu,vnu,scr
   character(60)::strng
   real(kr),parameter::up=1.000000001e0_kr
   real(kr),parameter::zero=0

   call gauleg(4,xg,wg)
   allocate(scr(2*npage+50))

   !--nu-bar from mf1
   call repoz(nendf)
   call findf(matd,1,mtd,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   ldg=l1h
   lnu=l2h
   if (mtd.eq.455) then
      if (ldg.eq.0) then
         call listio(nendf,0,0,scr,nb,nw)
         do while (nb.ne.0)
            call moreio(nendf,0,0,scr,nb,nw)
         enddo
      else
         call tab2io(nendf,0,0,scr,nb,nw)
         ne=n2h
         do i=1,ne
            call listio(nendf,0,0,scr,nb,nw)
            do while (nb.ne.0)
               call moreio(nendf,0,0,scr,nb,nw)
            enddo
         enddo
      endif
   endif
   nen=0
   if (lnu.eq.1) then
      call listio(nendf,0,0,scr,nb,nw)
      nc=n1h
      if (nc.gt.20) call error('nugrp','too many nu-bar coefficients',' ')
      do i=1,nc
         cpol(i)=scr(6+i)
      enddo
   else
      call rdtb1(nendf,x,nrn,nbn,jnn,nen,enu,vnu)
   endif

   !--sigma_f at tempin from the pendf tape
   call repoz(npend)
   call findf(matd,1,0,npend)
   call contio(npend,0,0,scr,nb,nw)
   idone=0
   do while (idone.eq.0)
      if (iverf.ge.5) call contio(npend,0,0,scr,nb,nw)
      if (iverf.ge.6) call contio(npend,0,0,scr,nb,nw)
      call hdatio(npend,0,0,scr,nb,nw)
      if (abs(c1h-tempin).le.tempin/10000) idone=1
      if (idone.eq.0) then
         if (c1h.gt.tempin) idone=2
         if (idone.eq.0) then
            call tomend(npend,0,0,scr)
            call contio(npend,0,0,scr,nb,nw)
            if (math.ne.matd) idone=2
         endif
      endif
   enddo
   if (idone.eq.2) then
      write(strng,'(''unable to find temp='',1p,e11.3)') tempin
      call error('nugrp',strng,' ')
   endif
   call findf(matd,3,18,npend)
   call contio(npend,0,0,scr,nb,nw)
   call rdtb1(npend,x,nrs,nbs,jns,nes,es,ss)

   !--weight function
   call egtwtf(zero,ef,idis,0,wtf)

   ks=1
   kn=1
   ip=1
   ir=1
   ipn=1
   irn=1
   do j=1,nunion
      ulo=un(j)
      uhi=un(j+1)
      fl=0
      sf=0
      vn=0
      e=ulo
      do while (e.lt.uhi/up)
         en=uhi
         do while (ks.le.nes)
            if (es(ks).gt.e*up) exit
            ks=ks+1
         enddo
         if (ks.le.nes) en=min(en,es(ks))
         if (nen.gt.0) then
            do while (kn.le.nen)
               if (enu(kn).gt.e*up) exit
               kn=kn+1
            enddo
            if (kn.le.nen) en=min(en,enu(kn))
         endif
         call egtwtf(e,ef,idis,0,wtf)
         if (ef.gt.e*up) en=min(en,ef)
         do k=1,4
            x=e+(en-e)*(1+xg(k))/2
            wk=wg(k)*(en-e)/2
            ! sigma_f (forward pointers, x increases)
            s=0
            if (x.ge.es(1).and.x.le.es(nes)) then
               do while (ip.lt.nes-1)
                  if (es(ip+1).gt.x) exit
                  ip=ip+1
               enddo
               do while (ir.lt.nrs)
                  if (ip+1.le.nbs(ir)) exit
                  ir=ir+1
               enddo
               law=jns(ir)
               call terp1(es(ip),ss(ip),es(ip+1),ss(ip+1),x,s,law)
            endif
            ! nu-bar
            if (lnu.eq.1) then
               v=0
               do i=nc,1,-1
                  v=v*x+cpol(i)
               enddo
            else if (x.le.enu(1)) then
               v=vnu(1)
            else if (x.ge.enu(nen)) then
               v=vnu(nen)
            else
               do while (ipn.lt.nen-1)
                  if (enu(ipn+1).gt.x) exit
                  ipn=ipn+1
               enddo
               do while (irn.lt.nrn)
                  if (ipn+1.le.nbn(irn)) exit
                  irn=irn+1
               enddo
               law=jnn(irn)
               call terp1(enu(ipn),vnu(ipn),enu(ipn+1),vnu(ipn+1),x,v,law)
            endif
            call egtwtf(x,ef,idis,0,phi)
            fl=fl+wk*phi
            sf=sf+wk*s*phi
            vn=vn+wk*v*s*phi
         enddo
         e=en
      enddo
      flu(j)=fl
      sfu(j)=sf
      vnu2(j)=vn
   enddo
   deallocate(scr)
   if (allocated(es)) deallocate(es,ss,nbs,jns)
   if (allocated(enu)) deallocate(enu,vnu,nbn,jnn)
   return
   end subroutine nuint

   subroutine grpav(mprint,tempin)
   !--------------------------------------------------------------------
   ! Compute multigroup cross sections for reactions needed in the
   ! calculation of the covariance matrices.  Calculation uses the
   ! union of the user specified group structure and the energy
   ! grid found in mfcov.
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides error,timer,repoz,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::mprint
   real(kr)::tempin
   ! internals
   integer::nwds,i,nb,nw,np1,nl,indx,mfold,mtold,nshold
   integer::nsz,imt,ng2,idis,ii,ig,ig2lo,idone,infdel
   real(kr)::sec,etop,time,e,thresh,enext,elo,ehi
   real(kr)::sig(10)
   real(kr)::flux(10,10)
   character(60)::strng
   character(66)::text
   character(4)::mtname(17)
   real(kr)::b(8),z(20),ans(1,1,2)
   character(4)::tz(20)
   equivalence(tz(1),z(1))
   integer::nt=1
   integer::nz=1
   integer::ngg=0
   real(kr),dimension(:),allocatable::scr
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::elow=1.e-5_kr
   real(kr),parameter::zero=0

   !--initialize
   if (iread.eq.2) call error('grpav',&
     'not coded for multimaterial group averaging.',' ')
   lgrpav=.true.  ! (DLA, IAEA, 3 Dec 2026)
   call timer(sec)
   write(nsyso,'(/'' computing multigroup cross sections'',&
     &33x,f8.1,''s'')') sec
   call egnwtf
   nwds=nunion+10
   if ((npage+50).gt.nwds) nwds=npage+50
   allocate(scr(nwds))
   nsigz=1
   sigz(1)=big
   nscr2=11
   ngout=-10  !careful ... must match ntp (colaps) and ntape (errorr)!
   call repoz(ngout)
   math=0
   mfh=0
   mth=0
   text=' '
   read(text,'(16a4,a2)') (tz(i),i=1,17)
   call tpidio(0,ngout,0,z,nb,nw)
   if (abs(egn(1)-elow).le.eps) egn(1)=elow
   etop=un(1+nunion)

   !--search for desired mat and temperatures on pendf tape
   call repoz(npend)
   call findf(matd,1,0,npend)
   call contio(npend,0,0,scr,nb,nw)
   idone=0
   do while (idone.eq.0)
      za=c1h
      awr=c2h
      if (iverf.ge.5) call contio(npend,0,0,scr,nb,nw)
      if (iverf.ge.6) call contio(npend,0,0,scr,nb,nw)
      call hdatio(npend,0,0,scr,nb,nw)
      if (abs(c1h-tempin).le.tempin/10000) idone=1
      if (idone.eq.0) then
         if (c1h.gt.tempin) idone=2
         if (idone.eq.0) then
            call tomend(npend,0,0,scr)
            call contio(npend,0,0,scr,nb,nw)
            if (math.ne.matd) idone=2
         endif
      endif
   enddo
   if (idone.eq.2) then
      write(strng,'(''unable to find temp='',1p,e11.3)') tempin
      call error('grpav',strng,' ')
   endif

   !--write head record for this material on gout tape.
   nsh=1
   math=matd
   mfh=1
   mth=451
   scr(1)=za
   scr(2)=awr
   scr(3)=0
   scr(4)=nz
   scr(5)=-11
   scr(6)=nt
   call contio(0,ngout,0,scr,nb,nw)
   scr(1)=tempin
   scr(2)=0
   scr(3)=nunion
   scr(4)=ngg
   scr(5)=nunion+4
   scr(6)=0
   nw=7
   scr(nw)=0
   nw=nw+1
   scr(nw)=sigz(1)
   np1=nunion+1
   do i=1,np1
      scr(i+nw)=un(i)
   enddo
   nw=nw+np1
   ! add a zero for the ngg+1 entry, redefine nwds for listio
   scr(nw+1)=0
   nwds=nt+nz+nunion+1+ngg+1
   nl=1
   scr(5)=nw
   indx=1
   call listio(0,ngout,0,scr,nb,nwds)
   do while (nb.ne.0)
      indx=indx+nwds
      call moreio(0,ngout,0,scr(indx),nb,nwds)
   enddo
   mfold=1
   mtold=451
   nshold=nsh
   call asend(ngout,0)

   !--store total cross section from pendf tape for later use

   !--if this is an infinite dilution calculation,
   !--omit the reading and storing of mt=1
   infdel=1
   do nsz=1,nsigz
      if (sigz(nsz).lt.1.e8_kr) infdel=0
   enddo
   if (infdel.eq.1) then
      nscr2=0
   else
      call findf(matd,3,1,npend)
      if (npend.lt.0) nscr2=-nscr2
      call repoz(nscr2)
      nsh=1
      math=1
      call afend(nscr2,0)
      call contio(npend,nscr2,0,scr,nb,nw)
      call tosend(npend,nscr2,0,scr)
      call amend(nscr2,0)
      call atend(nscr2,0)
      call repoz(nscr2)
   endif
   nsh=nshold

   !--main loop over reactions
   mfd=3
   do imt=1,nga
      mtd=iga(imt)
      if (mfcov.eq.34 .and. mtd.ne.mt34) cycle
      ! nu-bar (mfcov=31) without gendf tape: from mf1 and the pendf
      ! sigma_f (nugrp) (DLA, IAEA, 1 Dec 2026)
      if (mtd.eq.452.or.mtd.eq.455.or.mtd.eq.456) then
         if (mfold.ne.3) call afend(ngout,0)
         call nugrp(mtd,mprint)
         mfold=3
         mtold=mtd
         cycle
      endif
      if (mtd.eq.3) then
         call mess('grpav','mt3 cross sections are constructed',&
        ' from total minus elastic')
      else
         text=' '
         read(text,'(15a4)') (mtname(i),i=1,15)
         call timer(time)

         !--initialize
         ng2=2
         nl=1
         e=0
         call egtsig(e,thresh,idis,sig)

         ! for threshold less than highest union group
         if (thresh.le.etop) then
            call egtflx(e,enext,idis,flux,nl,nz)
            if (mprint.ne.0) then
               if (tempin.eq.zero) write(nsyso,'(/&
                 &'' group constants at t=zero deg k'',37x,f8.1,&
                 &''s'')') time
               if (tempin.ne.zero) write(nsyso,'(/&
                 &'' group constants at t='',1p,e9.3,'' deg k'',&
                 &32x,0p,f8.1,''s'')') tempin,time
               write(nsyso,'('' for mf'',i2,'' and mt'',i3,1x,15a4)')&
                 mfd,mtd,(mtname(ii),ii=1,15)
               write(nsyso,'(15x,''group'',5x,''constant'')')
            endif

            !--loop over initial energy groups
            do ig=1,nunion
               elo=un(ig)
               ehi=un(1+ig)
               ig2lo=0
               if (ehi.gt.thresh) then

                  !--compute the group integrals
                  enext=ehi
                  ans(1,1,1)=0
                  ans(1,1,2)=0
                  idone=0
                  do while (idone.eq.0)
                     call epanel(elo,enext,ans,nl,nz,ig2lo,33)
                     if (enext.eq.ehi) idone=1
                     if (idone.eq.0) then
                        elo=enext
                        enext=ehi
                     endif
                  enddo

                  !--write this group on gout tape.
                  nw=nl*nz*ng2
                  if (ans(1,1,1).ne.zero) then
                     ans(1,1,2)=ans(1,1,2)/ans(1,1,1)
                  else
                     ans(1,1,2)=zero
                  endif
                  if (mprint.ne.0) write(nsyso,&
                    '(14x,i4,5x,1p,e11.4)') ig,ans(1,1,2)
                  mfh=mfd
                  mth=mtd
                  if (mfh.ne.mfold) then
                     call afend(ngout,0)
                     mfh=mfd
                     mth=mtd
                  endif
                  if (mth.ne.mtold) then
                     b(1)=za
                     b(2)=awr
                     b(3)=nl
                     b(4)=nz
                     b(5)=0
                     b(6)=nunion
                     nwds=6
                     call contio(0,ngout,0,b,nb,nwds)
                     mfold=mfd
                     mtold=mtd
                  endif
                  if (ans(1,1,2).ne.zero.or.ig.eq.nunion) then
                     b(1)=tempin
                     b(2)=0
                     b(3)=ng2
                     b(4)=ig2lo
                     b(5)=nw
                     b(6)=ig
                     b(7)=ans(1,1,1)
                     b(8)=ans(1,1,2)
                     nwds=8
                     call listio(0,ngout,0,b,nb,nwds)
                  endif
               endif
            enddo
            call asend(ngout,0)

         ! write message if mt has threshold gt highest union energy
         else
            write(strng,'(''mf '',i2,'' mt '',i3)') mfd,mtd
            call mess('grpav',strng,&
              'has threshold gt highest union energy.')
         endif
      endif
   enddo

   !--grpav is finished.
   deallocate(scr)
   call afend(ngout,0)
   call amend(ngout,0)
   call atend(ngout,0)
   call timer(sec)
   write(nsyso,'(/'' group averaging completed'',&
     &43x,f8.1,''s''/)') sec
   return
   end subroutine grpav

   subroutine colaps
   !--------------------------------------------------------------------
   ! Collapse (or expand) all MTs on unit ngout to the union grid,
   ! and write the new data onto a new gout tape (ngout=-10).
   ! Method assumes the cross section and the flux are constant
   ! in energy within an input group.
   !--------------------------------------------------------------------
   use util ! provides repoz,error,closz,sigfig
   use endf ! provides endf routines and variables
   ! internals
   integer::ntp,matn,nun1,nwscr,nb,nw,ntw,nsigz,ng,ng1
   integer::is,i,ib,inuf,jg,nl,iscrx,ig2lo,np
   integer::iscr2,nwl,ipend,nwp
   character(60)::strng
   real(kr)::ea3,flxa,xnua,siga,ea1,ea2
   real(kr)::xnub,sigb,flxb,el,er,flux,temp
   real(kr)::eltst,ehtst,ea12,sfnuf,egu,chiu
   real(kr)::enl,enu,egl,dea,flxu,ovl
   integer::nz=1
   integer::nt=1
   integer::ngg=0
   real(kr),dimension(:),allocatable::scr,scr0,scr18
   real(kr),dimension(:),allocatable::ela
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::zero=0

   if (iwt.ne.0) call egnwtf
   ntp=-10  !careful ... must match ngout (grpav) and ntape (errorr)!
   matn=0
   nun1=nunion+1
   call repoz(ngout)
   call repoz(ntp)
   er=0.
   ea3=0
   flxa=0.
   xnua=0.
   siga=0.
   ea1=0.
   ea2=0.

   !--test that ngout is really a groupr output tape
   !--then set scratch space based on problem dependent variables
   nwscr=17
   allocate(scr(nwscr))
   call tpidio(ngout,0,0,scr,nb,nw)
   call contio(ngout,0,0,scr,nb,nw)
   if (n1h.ne.-1) call error('colaps','ngout is not a groupr output tape',' ')
   call contio(ngout,0,0,scr,nb,nw)
   call repoz(ngout)
   deallocate(scr)
   if (mffis.ne.6) then
      nwscr=max(17,n1h+6,nunion+10)
   else
      nwscr=max(17,3*n1h+13,nunion+10)
   endif
   if (nwscr.lt.npage+50) nwscr=npage+50
   allocate(scr(nwscr))
   nsh=0
   call tpidio(ngout,ntp,0,scr,nb,nw)

   !--loop over tape
  110 continue
   call contio(ngout,0,0,scr,nb,nw)
   if (math.eq.-1) go to 400
   if (mfh.ne.1.or.mth.ne.451)&
     call error('colaps','did not find expected mf1, mt451.',' ')
   if (math.ne.matn) go to 120
   ! skip later temperatures for this material
   call tomend(ngout,0,0,scr)
   go to 110
  120 continue
   ntw=n2h
   scr(6)=1
   call contio(0,ntp,0,scr,nb,nw)
   if (matn.ne.0) deallocate(ela)
   matn=math
   nsigz=l2h
   call listio(ngout,0,0,scr,nb,nw)
   tempin=c1h
   if (nw.gt.nwscr) call error('colaps','storage exceeded.',' ')
   is=1
   ng=l1h
   do while (nb.ne.0)
      is=is+nw
      if (is.gt.nwscr) call error('colaps','storage exceeded.',' ')
      call moreio(ngout,0,0,scr(is),nb,nw)
   enddo
   ng1=ng+1
   allocate(ela(ng1))
   is=6+ntw+nsigz
   do i=1,ng1
      ela(i)=sigfig(scr(i+is),ndig,0)
   enddo
   if (ela(1).gt.un(1)) call error('colaps',&
     'ngout group structure does not span union grid.',' ')
   ! (DLA, IAEA, 7 Dec 2026) gendf groups that contain several union
   ! groups: the values are constant in each gendf group and the flux
   ! proportional to the width, an approximation (with a threshold or
   ! resonances inside the group the covariances can differ much from
   ! the pendf ones); warning when the pendf tape is not given
   if (.not.lpgnd.and.math.eq.matd) then
      i=0
      jg=1
      do ib=1,nunion
         do while (jg.lt.ng.and.ela(jg+1).le.un(ib))
            jg=jg+1
         enddo
         if (un(ib).gt.ela(jg).and.un(ib).lt.ela(jg+1)) i=i+1
      enddo
      if (i.gt.0) then
         write(strng,'(i6,'' union bounds inside gendf groups:'')') i
         call mess('colaps',strng,&
           'values constant per gendf group; give npend too')
      endif
   endif
   scr(3)=nunion
   scr(4)=ngg
   scr(5)=nt+nz+nun1+1
   scr(6)=0
   scr(7)=0
   scr(8)=big
   do i=1,nun1
      scr(8+i)=un(i)
   enddo
   scr(9+nun1)=0
   nw=3+nun1
   call listio(0,ntp,0,scr,nb,nw)
   is=1
   do while (nb.ne.0)
      is=is+nw
      if (is.gt.nwscr) call error('colaps','storage exceeded.',' ')
      call moreio(0,ntp,0,scr(is),nb,nw)
   enddo
   call afend(ntp,0)
   call tofend(ngout,0,0,scr)

   !--loop over all sections of this mat
  210 continue
   call contio(ngout,0,0,scr,nb,nw)
   if (math.eq.0) go to 390
   if (mffis.gt.0 .and. mfh.gt.mffis) then
      go to 380
   else if (mfh.eq.mffis) then
      if (mth.eq.18) then
         go to 300
      else
         call tosend(ngout,0,0,scr)
         go to 210
      endif
   else
      if (mth.eq.0) go to 210
      if (mfh.gt.3) then
         call tosend(ngout,0,0,scr)
         go to 210
      endif
   endif
   scr(6)=nunion
   call contio(0,ntp,0,scr,nb,nw)
   nl=nint(scr(3))
   nz=nint(scr(4))
   if (nl.ne.1.or.nz.ne.1) call error('colaps',&
     'not coded for multiple sigma zeroes or legendre orders.',' ')
   ib=0
   inuf=0
   if (mth.eq.452.or.mth.eq.455.or.mth.eq.456) inuf=1

   !--skip over low energy groups in input grid.
   ea3=0
   do while (ea3.le.un(1))
      call listio(ngout,0,0,scr,nb,nw)
      jg=n2h
      flxa=scr(7)
      xnua=scr(8)
      siga=scr(8+inuf)
      ea1=ea3
      ea2=ela(jg)
      ea3=ela(1+jg)
   enddo

   !--loop over output groups
  230 continue
   ib=ib+1
   xnub=0
   sigb=0
   flxb=0
   el=un(ib)
  250 continue
   if (ea2.gt.un(1+ib)) go to 280
   if (ea2.gt.el) el=ea2
   er=un(1+ib)
   if (ea3.lt.er) er=ea3
   flux=flxa*(er-el)/(ea3-ea2)
   xnub=xnub+siga*xnua*flux
   sigb=sigb+siga*flux
   flxb=flxb+flux
   if (ea3.gt.un(1+ib)) go to 280
   if (ea3.eq.un(1+ib).and.ib.ge.nunion) go to 280
   call listio(ngout,0,0,scr,nb,nw)
   jg=n2h
   flxa=scr(7)
   xnua=scr(8)
   siga=scr(8+inuf)
   ea1=ea3
   ea2=ela(jg)
   ea3=ela(jg+1)
   el=ea1
   if (ea1.eq.un(1+ib)) go to 280
   go to 250

   !--write results for this group
  280 continue
   if (sigb.eq.zero.and.ib.lt.nunion) go to 230
   nw=2+inuf
   temp=0
   scr(1)=temp
   scr(2)=0
   scr(3)=nw
   scr(4)=1
   scr(5)=nw
   scr(6)=ib
   scr(7)=flxb
   scr(8)=0
   scr(8+inuf)=0
   if (sigb.ne.zero.and.flxb.ne.zero) then
      scr(8)=xnub/sigb
      scr(8+inuf)=sigb/flxb
   endif
   call listio(0,ntp,0,scr,nb,nw)
   if (ib.lt.nunion) go to 230
   call tosend(ngout,0,0,scr)
   call asend(ntp,0)
   go to 210

   !--fission spectrum (chi)
  300 continue

   !--need additional scratch space for chi processing
   if (allocated(scr18)) deallocate(scr18)
   if (allocated(scr0)) deallocate(scr0)
   allocate(scr18(ng1))
   allocate(scr0(8))
   call repoz(ngout)
   call findf(matd,3,18,ngout)
   do i=1,ng1
      scr18(i)=0
   enddo
   call contio(ngout,0,0,scr,nb,nw)
  310 continue
   call listio(ngout,0,0,scr,nb,nw)
   jg=n2h
   scr18(jg)=scr(7)
   if (jg.lt.ng) go to 310
   call findf(matd,mffis,18,ngout)
   call contio(ngout,0,0,scr,nb,nw)
   scr(6)=nunion

   !--write an mf5 cont record to ntp regardless of mffis
   mfh=5
   call contio(0,ntp,0,scr,nb,nw)

   !--read the sectrum.  if mffis=5, it is a simple incident
   !--neutron energy dependent vector.  otherwise, it comes
   !--from the mf6 matrix.
   if (mffis.eq.5) then
      call listio(ngout,0,0,scr,nb,nw)
      is=1
      do while (nb.ne.0)
         is=is+nw
         if (is.gt.nwscr) call error('colaps','storage exceeded',' ')
         call moreio(ngout,0,0,scr(is),nb,nw)
      enddo
   else

      !--this coding assumes a groupr mf6 file created from an
      !--original endf mf5 input file.  The form of a groupr mf6
      !--file created from an endf mf6 input file differs (and
      !--will be addressed in a future update)!

      !--start by reading the "isotropic" spectrum, save at scr(iscrx)
      ! modified (DLA, IAEA, 1 Dec 2026): a groupr mf6 matrix made from an
      ! endf mf6 spectrum (groupr mfd=8, e.g. FENDL-3.2 U-235, U-238 with
      ! MF6 LAW=7) has no ig=0 "isotropic" record: the first record is
      ! already a matrix row (it stopped with 'not ready for file6').
      iscrx=1+ng+6
      iscr2=iscrx+ng
      call listio(ngout,0,0,scr,nb,nw)
      ipend=0
      if (n2h.ne.0) ipend=1
      ig2lo=l2h
      np=n1h
      is=1
      do while (nb.ne.0)
         is=is+nw
         if (is.gt.nwscr) call error('colaps','storage exceeded',' ')
         call moreio(ngout,0,0,scr(is),nb,nw)
      enddo
      if (ipend.eq.1) then
         ! keep the first matrix row for the loop below (copied before
         ! scr(iscrx...) is cleared: the record may extend there)
         nwp=6+nint(scr(5))
         if (iscr2+nwp-1.gt.nwscr) call error('colaps',&
           'storage exceeded',' ')
         do i=nwp,1,-1
            scr(iscr2-1+i)=scr(i)
         enddo
      endif
      do i=1,ng
         scr(iscrx-1+i)=0
      enddo
      if (ipend.eq.0) then
         do i=1,np
            scr(iscrx+ig2lo-2+i)=scr(6+i)
         enddo
      endif
      do i=1,ng
         scr(6+i)=0
      enddo

      jg=0
      eltst=eclo
      ehtst=echi

      !--read the flux and either nu*sigf for groups in the
      !--"isotropic" energy range or nu*sigf*chi for higher
      !--energy groups and create a merged nu*sigf*chi vector
      !--for all groups in the eclo-to-echi energy interval,
      !--or for the group that encompasses efmean.
      do while(jg.lt.ng)
         if (ipend.eq.1) then
            ipend=0
            ig2lo=nint(scr(iscr2+3))
            np=nint(scr(iscr2+2))
            jg=nint(scr(iscr2+5))
         else
         call listio(ngout,0,0,scr(iscr2),nb,nw)
         ig2lo=l2h
         np=n1h
         jg=n2h
         is=iscr2
         do while (nb.ne.0)
            is=is+nw
            if (is.gt.nwscr) call error('colaps','storage exceeded.',' ')
            call moreio(ngout,0,0,scr(is),nb,nw)
         enddo
         endif
         flxa=scr(iscr2+6)
         ea1=ela(jg)
         ea2=ela(jg+1)
         if (igflag.ne.0) then
            eltst=ea1
            ehtst=ea2
         endif
         ! set flux weight only in the energy range
         if (efmean.ge.ehtst.or.efmean.le.eltst) then
            flxa=0
         else
            ea12=ea2-ea1
            if (ea1.lt.eltst) ea1=eltst
            if (ea2.gt.ehtst) ea2=ehtst
            flxa=flxa*(ea2-ea1)/ea12
         endif
         if(ig2lo.eq.0) then
            ! contribution comes from isotropic part of the spectrum
            sfnuf=scr(iscr2+7)
            do i=1,ng
               scr(6+i)=scr(6+i)+scr(iscrx-1+i)*flxa*sfnuf
            enddo
         else
            ! contribution comes from a matrix vector
            do i=2,np
               scr(4+ig2lo+i)=scr(4+ig2lo+i)+scr(iscr2+5+i)*flxa
            enddo
         endif
         ! if ea1>efmean, done.  Reset jg to force do while exit
         if (ea1.gt.efmean) jg=ng+1
      enddo

      !--normalize nu*sigf*chi
      sfnuf=0
      do i=1,ng
         sfnuf=sfnuf+scr(6+i)
      enddo
      do i=1,ng
         scr(6+i)=scr(6+i)/sfnuf
      enddo
      mfh=5

   endif

   !--translate GROUPR's chi and flux to nunion's group structure
   ! modified (DLA, IAEA, 7 Dec 2026): each groupr group is shared among
   ! the union groups it overlaps in proportion to the overlap width
   ! (chi and flux constant per unit energy within a groupr group), and
   ! the chi of a union group is its probability (sum of its shares).
   ! It was chiu/flxu, the chi of the whole groupr group in every union
   ! group inside it: fssigc then averaged these values with the flux,
   ! right only when the user groups are the groupr groups (with the
   ! evaluator grid, ign=-1, chi summed 2.15).  The branch for a union
   ! group spanning several groupr groups was never taken (its test used
   ! er and ea3 left by the mf3 loop, er<=ea3): only the first groupr
   ! group was counted.
   jg=1
   do 350 ib=1,nunion
      chiu=0
      flxu=0
      enl=un(ib)
      enu=un(ib+1)
      ! first groupr group that ends above the union group bound
      do while (jg.lt.ng.and.ela(jg+1).le.enl)
         jg=jg+1
      enddo
      ! shares of the groupr groups that overlap union group ib
      i=jg
      do while (i.le.ng)
         egl=ela(i)
         egu=ela(i+1)
         if (egl.ge.enu) exit
         dea=egu-egl
         ovl=min(egu,enu)-max(egl,enl)
         if (ovl.gt.zero.and.dea.gt.zero) then
            chiu=chiu+scr(i+6)*ovl/dea
            flxu=flxu+scr18(i)*ovl/dea
         endif
         i=i+1
      enddo

      !--write the union group flux and chi (using the groupr
      !--mf3 format even though it is mf5 data) to ntp.
      nw=2
      nwl=8
      temp=0
      scr0(1)=temp
      scr0(2)=0
      scr0(3)=nw
      scr0(4)=1
      scr0(5)=nw
      scr0(6)=ib
      scr0(7)=flxu
      ! chi of the union group: its probability (DLA, IAEA, 7 Dec 2026)
      scr0(8)=chiu
      call listio(0,ntp,0,scr0,nb,nw)
  350 continue
   call tosend(ngout,0,0,scr)
   call asend(ntp,0)
  380 continue
   call tomend(ngout,0,0,scr)
   call afend(ntp,0)
  390 continue
   call amend(ntp,0)
   go to 110

   !--finished
  400 continue
   call atend(ntp,0)
   call repoz(ngout)
!   call closz(ngout) !keep open for ngoutu

   !--now redefine ngout to be the colaps output tape
   ngout=ntp
   call repoz(ngout)
   deallocate(scr)
   deallocate(ela)
   if (allocated(scr18)) deallocate(scr18)
   if (allocated(scr0)) deallocate(scr0)
   return
   end subroutine colaps

   subroutine grpcol(mprint)
   !--------------------------------------------------------------------
   ! npend and ngout given (mfcov=33, 34): union-group cross sections
   ! and fluxes with the shape of the pendf averages (grpav) within each
   ! gendf group, normalized so that the gendf group averages (colaps)
   ! are kept.  The union grid has the covariance energies of the
   ! evaluation inside the user (gendf) groups; colaps alone takes the
   ! cross section constant in each gendf group and the flux
   ! proportional to the width, and the covariances collapsed with these
   ! weights can differ much from the pendf ones (thresholds,
   ! resonances).  (DLA, IAEA, 7 Dec 2026)
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides openz,closz,repoz
   ! externals
   integer::mprint
   ! internals
   integer::ngsave,na,nc

   ngsave=ngout
   ! pendf averages on the union grid (grpav writes the tape -10)
   call grpav(mprint,tempin)
   na=-17
   call openz(na,1)
   call cpytap(-10,na)
   ! gendf averages on the union grid (colaps writes the tape -10)
   ngout=ngsave
   call colaps
   ! combination on nc, copied back to -10
   nc=-19
   call openz(nc,1)
   call cmbgav(na,-10,ngsave,nc)
   call cpytap(nc,-10)
   ngout=-10
   call repoz(ngout)
   call closz(na)
   call closz(nc)
   ! fluxes of the groups without data: lanl estimate (gendf scale)
   lgrpav=.false.
   write(nsyso,'(/'' npend and ngout given: union-group values with'',&
     &'' the pendf shape in each gendf group,''/&
     &'' normalized to the gendf group averages'')')
   return
   end subroutine grpcol

   subroutine cpytap(nin,nout2)
   !--------------------------------------------------------------------
   ! Copy the tape nin on nout2 (both rewound before and after).
   ! (DLA, IAEA, 7 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,nout2
   ! internals
   integer::nb,nw
   real(kr),dimension(:),allocatable::b

   allocate(b(max(npage+50,nunion+50)))
   call repoz(nin)
   call repoz(nout2)
   call tpidio(nin,nout2,0,b,nb,nw)
   call contio(nin,nout2,0,b,nb,nw)
   do
      if (math.gt.0) call tomend(nin,nout2,0,b)
      call contio(nin,0,0,b,nb,nw)
      if (math.eq.-1) exit
      call contio(0,nout2,0,b,nb,nw)
   enddo
   call atend(nout2,0)
   call repoz(nin)
   call repoz(nout2)
   deallocate(b)
   return
   end subroutine cpytap

   subroutine cmbgav(na,nbt,ng0,nc)
   !--------------------------------------------------------------------
   ! Combine the union-group tapes of grpav (na, pendf) and colaps (nbt,
   ! gendf) on nc (see grpcol).  In each gendf group G:
   !   phi(u) = phiA(u) * PhiB(G)/PhiA(G)
   !   sig(u) = sigA(u) * [RB(G)/PhiB(G)] / [RA(G)/PhiA(G)]
   ! with Phi the sums of the fluxes and R of sig*phi over the union
   ! groups u of G, so that the gendf average RB/PhiB is kept.  Sections
   ! not on na, or groups G where the pendf gives no data, keep the
   ! colaps values (with phi).  Sections with nu-bar records (three
   ! words) are copied unchanged.  (DLA, IAEA, 7 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz,error,sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::na,nbt,ng0,nc
   ! internals
   integer::nb,nw,nwb,ntw,nsg,ngr,i,k,u,ig,nma,ka,nrec,loc,iw
   integer,dimension(:),allocatable::mga,mta
   real(kr),dimension(:),allocatable::b,ela,phia,phib,phi,sgb,sg
   real(kr),dimension(:),allocatable::pha,phb,ra,rb
   real(kr),dimension(:,:),allocatable::sga,rec
   logical::raw
   real(kr),parameter::zero=0
   integer,parameter::nmamax=500

   nwb=max(npage+50,nunion+50)
   allocate(b(nwb))

   !--gendf group bounds (mf1/mt451 of matd on ng0)
   call repoz(ng0)
   call tpidio(ng0,0,0,b,nb,nw)
   do
      call contio(ng0,0,0,b,nb,nw)
      if (math.eq.-1) call error('cmbgav','mat not on the gendf tape',' ')
      if (math.eq.matd.and.mfh.eq.1.and.mth.eq.451) exit
      if (math.gt.0) call tomend(ng0,0,0,b)
   enddo
   ntw=n2h
   nsg=l2h
   call listio(ng0,0,0,b,nb,nw)
   ngr=l1h
   loc=1
   do while (nb.ne.0)
      loc=loc+nw
      if (loc+npage.gt.nwb) call error('cmbgav','storage exceeded',' ')
      call moreio(ng0,0,0,b(loc),nb,nw)
   enddo
   allocate(ela(ngr+1))
   do i=1,ngr+1
      ela(i)=sigfig(b(6+ntw+nsg+i),ndig,0)
   enddo
   call repoz(ng0)

   !--gendf group of each union group (by its midpoint)
   allocate(mga(nunion))
   ig=1
   do u=1,nunion
      mga(u)=0
      do while (ig.lt.ngr.and.ela(ig+1).le.(un(u)+un(u+1))/2)
         ig=ig+1
      enddo
      if ((un(u)+un(u+1))/2.ge.ela(ig).and.&
        (un(u)+un(u+1))/2.lt.ela(ig+1)) mga(u)=ig
   enddo

   !--pendf union averages (na): cross sections and flux
   allocate(mta(nmamax),sga(nunion,nmamax),phia(nunion))
   sga=0
   phia=0
   nma=0
   call repoz(na)
   call tpidio(na,0,0,b,nb,nw)
   do
      call contio(na,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.3) then
         call tosend(na,0,0,b)
         cycle
      endif
      nma=nma+1
      if (nma.gt.nmamax) call error('cmbgav','too many sections',' ')
      mta(nma)=mth
      do
         call listio(na,0,0,b,nb,nw)
         u=n2h
         if (n1h.eq.2) then
            sga(u,nma)=b(8)
            if (phia(u).eq.zero) phia(u)=b(7)
         endif
         if (u.ge.nunion) exit
      enddo
      call tosend(na,0,0,b)
   enddo
   call repoz(na)

   !--gendf union flux (nbt): from any section that has the group
   allocate(phib(nunion))
   phib=0
   call repoz(nbt)
   call tpidio(nbt,0,0,b,nb,nw)
   do
      call contio(nbt,0,0,b,nb,nw)
      if (math.le.0) exit
      if (mth.eq.0) cycle
      if (mfh.ne.3) then
         call tosend(nbt,0,0,b)
         cycle
      endif
      do
         call listio(nbt,0,0,b,nb,nw)
         u=n2h
         if (phib(u).eq.zero) phib(u)=b(7)
         if (u.ge.nunion) exit
      enddo
      call tosend(nbt,0,0,b)
   enddo

   !--group sums of the fluxes and combined flux
   allocate(pha(ngr),phb(ngr),phi(nunion))
   pha=0
   phb=0
   do u=1,nunion
      ig=mga(u)
      if (ig.eq.0) cycle
      pha(ig)=pha(ig)+phia(u)
      phb(ig)=phb(ig)+phib(u)
   enddo
   do u=1,nunion
      ig=mga(u)
      phi(u)=phib(u)
      if (ig.eq.0) cycle
      if (pha(ig).gt.zero) phi(u)=phia(u)*phb(ig)/pha(ig)
   enddo

   !--write nc: mf3 sections combined, the rest copied
   allocate(sgb(nunion),sg(nunion),ra(ngr),rb(ngr),rec(9,nunion))
   call repoz(nbt)
   call repoz(nc)
   call tpidio(nbt,nc,0,b,nb,nw)
   do
      call contio(nbt,0,0,b,nb,nw)
      if (math.eq.-1) exit
      call contio(0,nc,0,b,nb,nw)
      if (math.eq.0.or.mth.eq.0) cycle
      if (mfh.ne.3) then
         call tosend(nbt,nc,0,b)
         cycle
      endif
      ! read the records of this section
      sgb=0
      raw=.false.
      nrec=0
      do
         call listio(nbt,0,0,b,nb,nw)
         u=n2h
         nrec=nrec+1
         if (n1h.ne.2) raw=.true.
         do iw=1,min(9,6+n1h)
            rec(iw,nrec)=b(iw)
         enddo
         if (n1h.eq.2) sgb(u)=b(8)
         if (u.ge.nunion) exit
      enddo
      call tosend(nbt,0,0,b)
      if (raw) then
         ! nu-bar records: unchanged
         do k=1,nrec
            do iw=1,9
               b(iw)=rec(iw,k)
            enddo
            nw=6+nint(b(5))
            call listio(0,nc,0,b,nb,nw)
         enddo
         call asend(nc,0)
         cycle
      endif
      ! pendf section of this mt
      ka=0
      do k=1,nma
         if (mta(k).eq.mth) ka=k
      enddo
      do u=1,nunion
         sg(u)=sgb(u)
      enddo
      if (ka.gt.0) then
         ra=0
         rb=0
         do u=1,nunion
            ig=mga(u)
            if (ig.eq.0) cycle
            ra(ig)=ra(ig)+sga(u,ka)*phia(u)
            rb(ig)=rb(ig)+sgb(u)*phib(u)
         enddo
         do u=1,nunion
            ig=mga(u)
            if (ig.eq.0) cycle
            if (ra(ig).gt.zero.and.pha(ig).gt.zero.and.phb(ig).gt.zero)&
              sg(u)=sga(u,ka)*(rb(ig)/phb(ig))/(ra(ig)/pha(ig))
         enddo
      endif
      do u=1,nunion
         if (sg(u).eq.zero.and.u.lt.nunion) cycle
         b(1)=0
         b(2)=0
         b(3)=2
         b(4)=1
         b(5)=2
         b(6)=u
         b(7)=phi(u)
         b(8)=sg(u)
         nw=8
         call listio(0,nc,0,b,nb,nw)
      enddo
      call asend(nc,0)
   enddo
   call atend(nc,0)
   call repoz(nbt)
   call repoz(nc)
   deallocate(b,ela,mga,mta,sga,phia,phib,pha,phb,phi,sgb,sg,ra,rb,rec)
   return
   end subroutine cmbgav

   subroutine uniong(nendf)
   !--------------------------------------------------------------------
   ! Form union of user's energy mesh with mfcov energy mesh.
   !--------------------------------------------------------------------
   use util ! provides error,sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::nendf
   ! internals
   integer::nunmax,nb,nw,istart,iend,i,j,ngnp1,k,in
   character(60)::strng
   real(kr),dimension(:),allocatable::scr1
   real(kr),dimension(:),allocatable::scr2

   !--initialize.
   nw=npage+50
   allocate(scr1(nw))
   nunmax=5000
   allocate(scr2(nunmax))
   if (iverf.gt.4) go to 120

   !--read energy mesh from mfcov.
   call findf(matd,mfcov,0,nendf)
   call contio(nendf,0,0,scr1,nb,nw)
   call contio(nendf,0,0,scr1,nb,nw)
   call listio(nendf,0,0,scr1,nb,nw)
   istart=7
   neni=0
  100 continue
   iend=nw
   do i=istart,iend,2
      neni=neni+1
      if (neni.gt.nenimx) call error('uniong',&
        'exceeded storage in mfcov energy grid.',' ')
      eni(neni)=scr1(i)
   enddo
   if (nb.gt.0) then
      call moreio(nendf,0,0,scr1,nb,nw)
      istart=1
      go to 100
   endif
   do i=1,neni
      eni(i)=sigfig(eni(i),ndig,0)
   enddo

   !--unionize energy mesh.
  120 continue
   j=1
   ngnp1=ngn+1
   k=0
   do 130 i=1,ngnp1
  140 if (eni(j).lt.egn(1)) go to 160
   if (eni(j).le.egn(i)) go to 150
   k=k+1
   if (k.gt.nunmax) call error('uniong',&
     'exceeded storage in union energy grid.',' ')
   scr2(k)=egn(i)
   go to 130
  150 k=k+1
   if (k.gt.nunmax) call error('uniong',&
     'exceeded storage in union energy grid.',' ')
   scr2(k)=eni(j)
   j=j+1
   if (j.le.neni.and.egn(i).ne.eni(j-1)) go to 140
   if (j.le.neni.and.egn(i).eq.eni(j-1)) go to 130

   !--finished with endf energies
   in=i
   go to 170

   !--treat endf energies below first group boundary
  160 continue
   if (j.eq.neni) go to 130
   j=j+1
   go to 140
  130 continue

   !--finished if all ngn energies are used, as higher mfcov
   !--energies are not of interest.
   go to 200

   !--all mfcov energies used, some ngn energies left.
  170 continue
   do i=in,ngnp1
      if (egn(i).ne.scr2(k)) then
         k=k+1
         if (k.gt.nunmax) call error('uniong',&
           'exceeded storage in union energy grid.',' ')
         scr2(k)=egn(i)
      endif
   enddo
  200 continue
   nunion=k-1
   do i=2,k
      if (scr2(i).le.scr2(i-1)) then
         write(strng,'(1p,e12.4,'' le '',1p,e12.4)')&
           scr2(i),scr2(i-1)
         call error('uniong','union energies out of order',strng)
      endif
   enddo
   allocate(un(k))
   do i=1,k
      un(i)=scr2(i)
   enddo
   deallocate(eni)
   deallocate(scr2)
   deallocate(scr1)

   return
   end subroutine uniong

   real(kr) function wtint(elo,ehi)
   !--------------------------------------------------------------------
   ! Integral of the weight function (egtwtf) from elo to ehi: panels on
   ! its steps and breakpoints, 4-point gauss-legendre in each (DLA,
   ! IAEA, 3 Dec 2026).
   !--------------------------------------------------------------------
   ! externals
   real(kr)::elo,ehi
   ! internals
   integer::k,idis
   real(kr)::e,en,x,ex,w,bq,xq(4),wq(4)
   real(kr),parameter::up=1.000000001e0_kr

   call gauleg(4,xq,wq)
   wtint=0
   e=elo
   do while (e.lt.ehi/up)
      call egtwtf(e,en,idis,0,w)
      if (en.le.e*up.or.en.gt.ehi) en=ehi
      bq=(en-e)/2
      do k=1,4
         x=e+bq*(1+xq(k))
         call egtwtf(x,ex,idis,0,w)
         wtint=wtint+wq(k)*bq*w
      enddo
      e=en
   enddo
   return
   end function wtint

   subroutine epanel(elo,ehi,ans,nl,nz,iglo,mfcov)
   !--------------------------------------------------------------------
   ! Perform generalized group constant integrals for one panel.
   ! The upper boundary of the panel is chosen to be the smallest
   ! of ehi, the next cross section point, and the next flux point.
   ! modified (DLA, IAEA, 30 Nov 2026): the mfcov=34 branch (legendre
   ! coefficients via egtlgc) was removed; mf34 data are averaged in
   ! mubgrp.  mfcov is kept in the argument list but not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nl,nz,iglo,mfcov
   real(kr)::elo,ehi,ans(nl,nz,*)
   ! internals
   integer::il,iz,n,k,idq
   real(kr)::enext,en,ehigh,bq,rr,x,wtf,s,xq(4),wq(4)
   real(kr)::sig(10),slst(10),flux(10,10),flst(10,10)
   integer::idisc=0
   integer::idiscf=0
   real(kr)::elast=0
   real(kr),parameter::delta=0.999995e0_kr
   save enext,flst,slst

   !--retrieve factors in integrands at lower boundary.
   il=1
   iz=1
   iglo=1
   if (idisc.ne.0.or.elo.ne.elast) then
      elast=elo
      call egtsig(elo,enext,idisc,slst)
      call egtflx(elo,en,idiscf,flst,nl,nz)
      if (en.eq.enext.and.idiscf.gt.idisc) idisc=idiscf
      if (en.lt.enext) idisc=idiscf
      if (en.lt.enext) enext=en
   endif

   !--retrieve cross section and flux at upper boundary.
   if (enext.lt.ehi) ehi=enext
   ehigh=ehi
   if (idisc.gt.0) ehigh=ehi*delta
   call egtsig(ehigh,enext,idisc,sig)
   call egtflx(ehigh,en,idiscf,flux,nl,nz)
   if (en.eq.enext.and.idiscf.gt.idisc) idisc=idiscf
   if (en.lt.enext) idisc=idiscf
   if (en.lt.enext) enext=en

   !--compute group cross sections and fluxes.
   ! modified (DLA, IAEA, 3 Dec 2026): at infinite dilution (nscr2=0,
   ! always the case in errorr) 4-point gauss-legendre in the panel, the
   ! cross section linear between the panel ends (pendf points) and the
   ! weight function evaluated at the nodes.  The trapezoid on the
   ! steps of the weight function (1 % for iwt=6) was 1 % high for the
   ! flux and sigma*phi on the steep fusion tail of iwt=6 above 14 MeV
   ! (ENDF/B-VIII.0 U-235 elastic, 17.3-18.9 MeV: flux +0.99 %, sigma
   ! -2e-4); the group sigma is then within 1e-6 of the exact integral.
   if (nscr2.eq.0.and.ehigh.gt.elo) then
      call gauleg(4,xq,wq)
      bq=(ehigh-elo)/2
      do k=1,4
         x=elo+bq*(1+xq(k))
         call egtwtf(x,en,idq,0,wtf)
         ans(il,iz,1)=ans(il,iz,1)+wq(k)*bq*wtf
         do n=1,nl
            s=slst(n)+(sig(n)-slst(n))*(x-elo)/(ehigh-elo)
            ans(n,iz,2)=ans(n,iz,2)+wq(k)*bq*wtf*s
         enddo
      enddo
   else
      bq=(ehigh-elo)/2
      ans(il,iz,1)=ans(il,iz,1)+(flux(iz,il)+flst(iz,il))*bq
      do n=1,nl
         rr=(sig(n)*flux(iz,il)+slst(n)*flst(iz,il))*bq
         ans(n,iz,2)=ans(n,iz,2)+rr
      enddo
   endif

   !--save last values.
   elast=ehi
   do n=1,nl
      slst(n)=sig(n)
   enddo
   flst(1,1)=flux(1,1)
   if (en.eq.enext.and.idiscf.gt.idisc) idisc=idiscf
   if (en.lt.enext) idisc=idiscf
   if (en.lt.enext) enext=en

   return
   end subroutine epanel

   subroutine egngpn(ign,ngn,egn)
   !-------------------------------------------------------------------
   ! Generate requested neutron group structure or read in from
   ! the system input file in the form of an ENDF list record
   !
   !    ign     meaning
   !    ---     ---------------------------------------
   ! abs(1)     arbitrary structure (read in)
   !     2      CSEWG 239 group structure
   !     3      LANL 30 group structure
   !     4      ANL 27 group structure
   !     5      RRD 50 group structure
   !     6      GAM-I 68 group structure
   !     7      GAM-II 100 group structure
   !     8      LASER-THERMOS 35 group
   !     9      EPRI-CPM/WIMS 69 group structure
   !    10      LANL 187-group structure
   !    11      LANL 70-group structure
   !    12      SAND-II 620-group structure
   !    13      LANL 80-group structure
   !    14      EURLIB 100-group structure
   !    15      SAND-IIA 640-group structure
   !    16      VITAMIN-E 174-group structure
   !    17      VITAMIN-J 175-group structure
   !    18      XMAS 172-group structure
   !    19      ECCO  33-group structure
   !    20      ECCO 1968-group structure
   !    21      TRIPOLI 315-group structure
   !    22      XMASLWC 172-group structure
   !    23      VIT-J lwpc 175-group structure
   !    24      SHEM CEA 281-group structure
   !    25      SHEM EPM 295-group structure
   !    26      SHEM CEA/EPM 361-group structure
   !    27      SHEM EPM 315-group structure
   !    28      RAHAB AECL 89-group structure
   !    29      CCFE   660-group structure
   !    30      UKAEA 1025-group structure
   !    31      UKAEA 1067-group structure
   !    32      UKAEA 1102-group structure
   !    33      UKAEA  142-group structure
   !    34      LANL 618-group structure
   !
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides error
   use groupm ! provides gengpn
   ! externals
   integer::ign,ngn
   real(kr),dimension(:),allocatable::egn
   ! internals
   integer::ig,ngp
   real(kr)::ew,ewmin

   call gengpn(ign,ngn,egn)
   ewmin=1.05e0_kr
   do ig=1,ngn
      if (egn(ig+1).lt.0.1e0_kr) then
         ew=egn(ig+1)/egn(ig)
         if (ew.lt.ewmin) ewmin=ew
      endif
   enddo
   if (ewmin.lt.1.05e0_kr) then
      eskip4=1.0e0_kr+0.5e0_kr*(ewmin-1.0e0_kr)
   endif

   !--prepare union of users grid with endf covariance grid.
   ngp=ngn+1
   do ig=1,ngp
      egn(ig)=sigfig(egn(ig),ndig,0)
   enddo
   call uniong(nendf)
   ! il0=2 with mfcov=33 (DLA, IAEA, 3 Dec 2026): output groups = union
   ! grid (user groups + mf33 + mf34/mt34 energies), as ign=-1
   if (ign.eq.-1.or.(mfcov.eq.33.and.il0.eq.2)) then
      write(nsyso,'(/&
        &'' union structure (= user structure) has'',i5,&
        &'' groups''/)') nunion
      if (allocated(egn)) deallocate(egn)
      allocate(egn(nunion+1))
      do ig=1,nunion
         egn(ig)=un(ig)
      enddo
      egn(nunion+1)=un(1+nunion)
      ngn=nunion
   else
      write(nsyso,'(/'' union structure has'',i5,'' groups''/)')&
        nunion
   endif
   do ig=1,nunion
      write(nsyso,'(1x,i5,6x,1p,e11.5,''  -  '',e11.5)')&
        ig,un(ig),un(1+ig)
   enddo
   return
   end subroutine egngpn

   subroutine egnwtf
   !--------------------------------------------------------------------
   ! Set up calculation of weight functions or read in arbitary
   ! function in the form of an ENDF TAB1 record or
   ! read in parameters for an analytic weight function.
   !
   !    iwt     meaning
   !    ---     -------
   !     1      read in
   !     2      constant
   !     3      1/e
   !     4      1/e + fission spectrum + thermal maxwellian
   !     5      epri-cell lwr
   !     6      (thermal) -- (1/e) -- (fission + fusion)
   !     7      same with t-dep thermal part
   !     8      thermal--1/e--fast reactor--fission + fusion
   !     9      extended claw weight function
   !    10      claw with t-dependent thermal part
   !    11      vitamin-e weight function (ornl-5505)
   !    12      vit-e with t-dep thermal part
   !
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use util ! provides openz,error
   ! internals
   integer::iwtt,i,iww,iw
   real(kr)::pwr
   real(kr),dimension(:),allocatable::win
   real(kr),dimension(92),parameter::w1=(/&
     0.e0_kr,0.e0_kr,0.e0_kr,0.e0_kr,1.e0_kr,88.e0_kr,88.e0_kr,&
     5.e0_kr,1.e-5_kr,5.25e-4_kr,.009e0_kr,.355e0_kr,.016e0_kr,&
     .552e0_kr,.024e0_kr,.712e0_kr,.029e0_kr,.785e0_kr,.033e0_kr,&
     .829e0_kr,.043e0_kr,.898e0_kr,.05e0_kr,.918e0_kr,.054e0_kr,&
     .921e0_kr,.059e0_kr,.918e0_kr,.07e0_kr,.892e0_kr,.09e0_kr,&
     .799e0_kr,.112e0_kr,.686e0_kr,.14e0_kr,.52e0_kr,.17e0_kr,&
     .383e0_kr,.21e0_kr,.252e0_kr,.3e0_kr,.108e0_kr,.4e0_kr,&
     .0687e0_kr,.49e0_kr,.051e0_kr,.57e0_kr,.0437e0_kr,.6e0_kr,&
     .0413e0_kr,1.e0_kr,.024914e0_kr,1.01e3_kr,3.7829e-5_kr,2.e4_kr,&
     2.2257e-6_kr,3.07e4_kr,1.5571e-6_kr,6.07e4_kr,9.1595e-7_kr,&
     1.2e5_kr,5.7934e-7_kr,2.01e5_kr,4.3645e-7_kr,2.83e5_kr,&
     3.8309e-7_kr,3.56e5_kr,3.6926e-7_kr,3.77e5_kr,3.4027e-7_kr,&
     3.99e5_kr,2.7387e-7_kr,4.42e5_kr,1.0075e-7_kr,4.74e5_kr,&
     2.1754e-7_kr,5.02e5_kr,2.6333e-7_kr,5.4e5_kr,3.0501e-7_kr,&
     6.5e5_kr,2.9493e-7_kr,7.7e5_kr,2.5005e-7_kr,9.e5_kr,&
     2.1479e-7_kr,9.41e5_kr,1.7861e-7_kr,1.e6_kr,9.1595e-8_kr,&
     1.05e6_kr,1.1518e-7_kr/)
   real(kr),dimension(92),parameter::w2=(/&
     1.12e6_kr,1.3648e-7_kr,1.19e6_kr,1.5479e-7_kr,1.21e6_kr,&
     1.5022e-7_kr,1.31e6_kr,6.8696e-8_kr,1.4e6_kr,1.2182e-7_kr,&
     2.22e6_kr,5.9033e-8_kr,2.35e6_kr,9.1595e-8_kr,2.63e6_kr,&
     3.9981e-8_kr,3.e6_kr,3.1142e-8_kr,4.e6_kr,1.7073e-8_kr,&
     5.e6_kr,9.0679e-9_kr,6.e6_kr,4.7153e-9_kr,8.e6_kr,1.2276e-9_kr,&
     1.e7_kr,3.0953e-10_kr,1.257e7_kr,2.4619e-10_kr,1.26e7_kr,&
     3.4731e-10_kr,1.27e7_kr,1.0357e-9_kr,1.28e7_kr,2.8436e-9_kr,&
     1.29e7_kr,7.191e-9_kr,1.3e7_kr,1.6776e-8_kr,1.31e7_kr,&
     3.6122e-8_kr,1.32e7_kr,7.1864e-8_kr,1.33e7_kr,1.3222e-7_kr,&
     1.34e7_kr,2.2511e-7_kr,1.35e7_kr,3.5512e-7_kr,1.36e7_kr,&
     5.1946e-7_kr,1.37e7_kr,7.0478e-7_kr,1.38e7_kr,8.8825e-7_kr,&
     1.39e7_kr,1.0408e-6_kr,1.407e7_kr,1.154e-6_kr,1.42e7_kr,&
     1.087e-6_kr,1.43e7_kr,9.5757e-7_kr,1.44e7_kr,7.7804e-7_kr,&
     1.45e7_kr,6.0403e-7_kr,1.46e7_kr,4.3317e-7_kr,1.47e7_kr,&
     2.9041e-7_kr,1.48e7_kr,1.8213e-7_kr,1.49e7_kr,1.0699e-7_kr,&
     1.5e7_kr,5.8832e-8_kr,1.51e7_kr,3.0354e-8_kr,1.52e7_kr,&
     1.4687e-8_kr,1.53e7_kr,6.6688e-9_kr,1.54e7_kr,2.845e-9_kr,&
     1.55e7_kr,1.1406e-9_kr,1.5676e7_kr,1.978e-10_kr,2.e7_kr,&
     1.5477e-10_kr/)
   real(kr),dimension(66),parameter::w8=(/&
     0.e0_kr,0.e0_kr,0.e0_kr,0.e0_kr,1.e0_kr,29.e0_kr,29.e0_kr,&
     5.e0_kr,.139000e-03_kr,.751516e-03_kr,.100000e-01_kr,&
     .497360e-01_kr,.200000e-01_kr,.754488e-01_kr,.400000e-01_kr,&
     .107756e+00_kr,.600000e-01_kr,.110520e+00_kr,.800000e-01_kr,&
     .101542e+00_kr,.100000e+00_kr,.884511e-01_kr,.614000e+02_kr,&
     .144057e-03_kr,.788930e+02_kr,.217504e-03_kr,.312030e+03_kr,&
     .127278e-02_kr,.179560e+04_kr,.236546e-02_kr,.804730e+04_kr,&
     .114311e-02_kr,.463090e+05_kr,.387734e-03_kr,.161630e+06_kr,&
     .125319e-03_kr,.639280e+06_kr,.207541e-04_kr,.286500e+07_kr,&
     .216111e-05_kr,.472370e+07_kr,.748998e-06_kr,.100000e+08_kr,&
     .573163e-07_kr,.127900e+08_kr,.940528e-08_kr,.129000e+08_kr,&
     .973648e-08_kr,.135500e+08_kr,.985038e-07_kr,.137500e+08_kr,&
     .176388e-06_kr,.139500e+08_kr,.239801e-06_kr,.140700e+08_kr,&
     .251963e-06_kr,.141900e+08_kr,.239298e-06_kr,.143900e+08_kr,&
     .176226e-06_kr,.145900e+08_kr,.992422e-07_kr,.155500e+08_kr,&
     .150737e-08_kr,.200000e+08_kr,.725000e-10_kr/)
   real(kr),dimension(102),parameter::w9=(/&
     0.e0_kr,0.e0_kr,0.e0_kr,0.e0_kr,1e0_kr,47e0_kr,47e0_kr,5e0_kr,&
      1.39e-4_kr,3.019e6_kr,5.e-4_kr,1.07e7_kr,1.e-3_kr,2.098e7_kr,&
      5.e-3_kr,8.939e7_kr,1.e-2_kr,1.4638e8_kr,2.5e-2_kr,2.008e8_kr,&
      4.e-2_kr,1.7635e8_kr,5.e-2_kr,1.478e8_kr,1.e-1_kr,4.e7_kr,&
      1.4e-1_kr,1.13e7_kr,1.5e-1_kr,7.6e6_kr,4.14e-1_kr,2.79e6_kr,&
      1.13e0_kr,1.02e6_kr,3.06e0_kr,3.77e5_kr,8.32e0_kr,1.39e5_kr,&
      2.26e1_kr,5.11e4_kr,6.14e1_kr,1.88e4_kr,1.67e2_kr,6.91e3_kr,&
      4.54e2_kr,2.54e3_kr,1.235e3_kr,9.35e2_kr,3.35e3_kr,3.45e2_kr,&
      9.12e3_kr,1.266e2_kr,2.48e4_kr,4.65e1_kr,6.76e4_kr,1.71e1_kr,&
      1.84e5_kr,6.27e0_kr,3.03e5_kr,3.88e0_kr,5.e5_kr,3.6e0_kr,&
      8.23e5_kr,2.87e0_kr,1.353e6_kr,1.75e0_kr,1.738e6_kr,1.13e0_kr,&
      2.232e6_kr,0.73e0_kr,2.865e6_kr,0.4e0_kr,3.68e6_kr,2.05e-1_kr,&
      6.07e6_kr,3.9e-2_kr,7.79e6_kr,1.63e-2_kr,1.e7_kr,6.5e-3_kr,&
      1.2e7_kr,7.6e-3_kr,1.3e7_kr,1.23e-2_kr,1.35e7_kr,2.64e-2_kr,&
      1.4e7_kr,1.14e-1_kr,1.41e7_kr,1.14e-1_kr,1.42e7_kr,1.01e-1_kr,&
      1.43e7_kr,6.5e-2_kr,1.46e7_kr,1.49e-2_kr,1.5e7_kr,4.e-3_kr,&
      1.6e7_kr,1.54e-3_kr,1.7e7_kr,0.85e-3_kr/)
   real(kr),parameter::zero=0

   iwtt=iabs(iwt)
   if (allocated(wght)) deallocate(wght)

   !--arbitrary
   if (iwtt.eq.1) then
      write(nsyso,'(/'' weight function......read in'')')
      iw=10000
      allocate(win(iw))
      do i=1,iw
         win(i)=0
      enddo
      read(nsysi,*) (win(i),i=1,iw)
      iww=0
      do i=1,iw
         if (win(i).ne.zero) iww=i
      enddo
      allocate(wght(iww))
      do i=1,iww
         wght(i)=win(i)
      enddo
      deallocate(win)

   !--constant
   else if (iwtt.eq.2) then
      write(nsyso,'(/'' weight function......constant for all l'')')

   !--1/e
   else if (iwtt.eq.3) then
      write(nsyso,'(/'' weight function......1/e for all l'')')

   !--1/e+fission+thermal
   else if (iwtt.eq.4) then
      read(nsysi,*) eb,tb,ec,tc
      if (eb.gt.50*tb) then
         ab=1
         ac=0
      else
         ab=1/(exp(-eb/tb)*eb**2)
         pwr=3
         pwr=pwr/2
         ac=1/(exp(-ec/tc)*ec**pwr)
      endif
      iw=6
      allocate(wght(iw))
      wght(1)=eb
      wght(2)=tb
      wght(3)=ab
      wght(4)=ec
      wght(5)=tc
      wght(6)=ac
      write(nsyso,'(/&
        &'' weight function......thermal + 1/e + fission''/&
        &'' thermal breakpoint and temperature  '',1p,2e12.4/&
        &'' fission breakpoint and temperature  '',2e12.4)')&
        eb,tb,ec,tc

   !--epri-cell light water reactor weight.
   else if (iwtt.eq.5) then
      write(nsyso,'(/'' weight function......epri-cell lwr'')')
      iw=184
      allocate(wght(iw))
      do i=1,92
         wght(i)=w1(i)
      enddo
      do i=1,92
         wght(i+92)=w2(i)
      enddo

   !--(thermal) -- (1/e) -- (fission + fusion)
   else if (iwtt.eq.6.or.iwtt.eq.7) then
      write(nsyso,'(/&
        &'' weight function......(thermal) -- (1/e) -- '',&
        &''(fission + fusion)'')')
      if (iwtt.gt.6) write(nsyso,'(22x,''temperature dependent'')')

   !--thermal--1/e--fast reactor--fission + fusion
   else if (iwtt.eq.8) then
      write(nsyso,'(/&
        &'' weight function...thermal--1/e--fast reactor--'',&
        &''fission + fusion'')')
      iw=66
      allocate(wght(iw))
      do i=1,66
         wght(i)=w8(i)
      enddo

   !--extended claw weight function
   else if (iwtt.eq.9.or.iwtt.eq.10) then
      write(nsyso,'(/&
        &'' weight function......extended claw weight function'')')
      if (iwtt.gt.9) then
         write(nsyso,'(22x,''temperature dependent'')')
      endif
      iw=102
      allocate(wght(iw))
      do i=1,102
         wght(i)=w9(i)
      enddo

   !--vitamin-e weight function
   else if (iwtt.eq.11.or.iwtt.eq.12) then
      write(nsyso,'(/,'' weight function......vitamin-e'')')
      if (iwtt.gt.11) write(nsyso,'(22x,''temperature dependent'')')

   !--illegal iwt
   else
      call error('egnwtf','illegal weight function requested.',' ')
   endif
   return
   end subroutine egnwtf

   subroutine egtwtf(e,enext,idis,lord,wtf)
   !--------------------------------------------------------------------
   ! Retrieve or compute required legendre component of the
   ! weight function constructed or read in by egnwtf.
   !--------------------------------------------------------------------
   use endf ! provides terpa
   use util ! provides sigfig
   use physics ! provides bk
   ! externals
   integer::idis,lord
   real(kr)::e,enext,wtf
   ! internals
   integer::ip,ir,iwtt,ipl
   real(kr)::test,ea,eb,enxt,tt,cc,step,bb,pow
   real(kr),parameter::con1=7.45824e7_kr
   real(kr),parameter::con2=1.e0_kr
   real(kr),parameter::con3=1.44934e-9_kr
   real(kr),parameter::con4=3.90797e-2_kr
   real(kr),parameter::con5=2.64052e-5_kr
   real(kr),parameter::con6=6.76517e-2_kr
   real(kr),parameter::en1=.414e0_kr
   real(kr),parameter::en2=2.12e6_kr
   real(kr),parameter::en3=1.e7_kr
   real(kr),parameter::en4=1.252e7_kr
   real(kr),parameter::en5=1.568e7_kr
   real(kr),parameter::therm=.0253e0_kr
   real(kr),parameter::theta=1.415e6_kr
   real(kr),parameter::fusion=2.5e4_kr
   real(kr),parameter::ep=1.407e7_kr
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::s110=1.10e0_kr
   real(kr),parameter::s101=1.01e0_kr
   real(kr),parameter::s1002=1.002e0_kr
   real(kr),parameter::s1005=1.005e0_kr
   real(kr),parameter::s10001=1.0001e0_kr
   real(kr),parameter::tenth=0.1e0_kr
   real(kr),parameter::half=0.5e0_kr
   real(kr),parameter::two=2.e0_kr
   real(kr),parameter::veb=5.e5_kr
   real(kr),parameter::wt6a=.054e0_kr
   real(kr),parameter::wt6b=1.57855e-3_kr
   real(kr),parameter::wt6c=2.1e6_kr
   real(kr),parameter::wt6d=2.32472e-12_kr
   real(kr),parameter::wt6e=1.4e6_kr
   real(kr),parameter::wt6f=2.5e4_kr
   real(kr),parameter::wt6g=1.407e7_kr
   real(kr),parameter::wt6h=2.51697e-11_kr
   real(kr),parameter::wt6i=1.6e6_kr
   real(kr),parameter::wt6j=3.3e5_kr
   real(kr),parameter::wt10a=.15e0_kr
   real(kr),parameter::wt10b=300.e0_kr
   real(kr),parameter::wt10c=1.15e6_kr
   real(kr),parameter::exmin=-89.e0_kr
   real(kr),parameter::zero=0
   save ir,ip,ipl,step

   !--initialize
   idis=0
   if (e.eq.zero) then
      ip=2
      ir=1
      ipl=0
      enext=emax
      step=s110
      return
   endif

   !--branch to desired method
   iwtt=iabs(iwt)

   !--tabulated
   if (iwtt.eq.1.or.iwtt.eq.5.or.iwtt.eq.8.or.iwtt.eq.9) then
       call terpa(wtf,e,enext,idis,wght,ip,ir)
       if (wtf.ne.zero) then
          if (ip.ne.ipl) then
             step=s10001*(enext/e)**tenth
             ipl=ip
          endif
          enxt=step*e
          if (enxt.gt.s101*e) enxt=s101*e
          if (enext.gt.enxt) idis=0
          if (enext.gt.enxt) enext=enxt
       endif

   !--constant for all orders
   else if (iwtt.eq.2) then
      wtf=1
      enext=s101*e

   !--1/e for all orders
   else if (iwtt.eq.3) then
      wtf=1/e
      enext=s101*e

   !--thermal + 1/e + fission
   !--wght(1) to wght(6) are eb, tb, ab, ec, tc, ac
   else if (iwtt.eq.4) then
      if (e.le.wght(1)) then
         wtf=wght(3)*e*exp(-e/wght(2))
         enext=s101*e
         if (e.lt.wght(1).and.enext.gt.wght(1)) enext=wght(1)
      else if (e.le.wght(4)) then
         wtf=1/e
         enext=s101*e
         if (e.lt.wght(4).and.enext.gt.wght(4)) enext=wght(4)
      else
         wtf=wght(6)*sqrt(e)*exp(-e/wght(5))
         enext=s101*e
      endif

   !--(thermal) -- (1/e) -- (fission + fusion)
   !--with optional t dependence
   else if (iwtt.eq.6.or.iwtt.eq.7) then
      tt=wt6a
      if (iwtt.gt.6) tt=tempin*bk
      bb=2*tt
      cc=1
      if (iwtt.gt.6) cc=wt6b*exp(two)/bb**2
      if (e.le.bb) then
         wtf=cc*e*exp(-e/tt)
         enext=s101*e
      else if (e.le.wt6c) then
         wtf=wt6b/e
         enext=s101*e
      else
         wtf=wt6d*sqrt(e)*exp(-e/wt6e)
         pow=-(sqrt(e/wt6f)-sqrt(wt6g/wt6f))**2/2
         if (pow.gt.exmin) wtf=wtf+wt6h*exp(pow)
         enext=s101*e
         test=wt6i
         if (abs(e-wt6g).le.test) enext=s1005*e
         test=wt6j
         if (abs(e-wt6g).le.test) enext=s1002*e
      endif

   !--temperature-dependent thermal part
   else if (iwtt.eq.10) then
      ea=bk*tempin
      eb=wt10a*tempin/wt10b
      if (e.lt.eb) then
         wtf=wt10c*(e/eb**2)*exp(-(e-eb)/ea)
         enext=s101*e
         if (enext.gt.eb) enext=eb
      else
         call terpa(wtf,e,enext,idis,wght,ip,ir)
         if (wtf.eq.zero) then
            enext=emax
         else
            if (ip.ne.ipl) then
               step=s10001*(enext/e)**tenth
               ipl=ip
            endif
            enxt=step*e
            if (enxt.gt.s101*e) enxt=s101*e
            if (enext.gt.enxt) idis=0
            if (enext.gt.enxt) enext=enxt
         endif
      endif

   !--vitamin-e weight function (ornl-5510)
   !--with optional t dependence
   else if (iwtt.eq.11.or.iwtt.eq.12) then
      enext=s101*e
      if (e.lt.en1) then
         tt=therm
         if (iwtt.gt.11) tt=tempin*bk
         cc=con1
         if (iwtt.gt.11) cc=con2*exp(en1/tt)/en1**2
         wtf=cc*e*exp(-e/tt)
         if (enext.gt.en1) enext=en1
      else if (e.lt.en2) then
         wtf=con2/e
         if (enext.gt.en2) enext=en2
      else if (e.lt.en3) then
         wtf=con3*e**half*exp(-e/theta)
         if (enext.gt.en3) enext=en3
      else if (e.lt.en4) then
         wtf=con4/e
         if (enext.gt.en4) enext=en4
      else if (e.lt.en5) then
         wtf=con5*exp(-5*(e**half-ep**half)**2/fusion)
         if (abs(e-ep).le.veb) enext=s1002*e
         if (enext.gt.en5) enext=en5
      else
         wtf=con6/e
      endif
   endif

   !--warn User when the weight function is zero; it most likely means
   !  the xs energy range extends beyond the weight function energy
   !  range.
   if (wtf.eq.zero.and.mwtf.eq.0) then
      mwtf=1
      call mess('egtwtf',&
                'xs energy range exceeds weight function range',&
                'some multgroup data may be suspect')
   endif

   !--return enext on an even grid
   enext=sigfig(enext,7,0)
   return
   end subroutine egtwtf

   subroutine egtflx(e,enext,idis,flux,nl,nz)
   !--------------------------------------------------------------------
   ! Retrieve or compute weighting fluxes.
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   ! externals
   integer::idis,nl,nz
   real(kr)::e,enext,flux(10,10)
   ! internals
   integer::nb,nw,iz,il,idisc,l
   real(kr)::en,tmin,wtf,t
   real(kr)::tot(10)
   real(kr),dimension(:),allocatable::atot
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::zero=0
   save atot

   !--initialize.
   if (e.eq.zero) then
      call egtwtf(e,en,idis,l,wtf)
      if (nscr2.eq.0) return
      call findf(matd,3,1,nscr2)
      nw=npage+50
      if (.not.allocated(atot)) allocate(atot(nw))
      call contio(nscr2,0,0,atot,nb,nw)
      call gety2(e,enext,idis,t,nscr2,atot)
      return
   endif

   !--compute self-shielded point flux assuming flux
   !--is proportional to the inverse total cross section.
   !--test for infinite dilution (i.e., nscr2=0)
   if (nscr2.eq.0) then
      enext=big
   else
      call gety2(e,enext,idis,t,nscr2,atot)
      do iz=1,nz
         tot(iz)=t
      enddo
   endif
   do il=1,nl
      l=il-1
      call egtwtf(e,en,idisc,l,wtf)
      if (en.lt.enext) idis=idisc
      if (en.lt.enext) enext=en
      do iz=1,nz
         flux(iz,il)=wtf
         if (nscr2.ne.0) then
            tmin=1
            tmin=tmin/1000
            if (tot(iz).le.zero) tot(iz)=tmin
            if (il.eq.1) then
               flux(iz,1)=flux(iz,1)/(1+tot(iz)/sigz(iz))
            else
               flux(iz,il)=flux(iz,il-1)/(1+tot(iz)/sigz(iz))
            endif
         endif
      enddo
   enddo
   return
   end subroutine egtflx

   subroutine egtsig(e,enext,idis,sig)
   !--------------------------------------------------------------------
   ! Retrieve the reaction cross-section defined by MFD and MTD.
   ! Remove discontinuities by moving second point up by eps.
   ! Initialize if e=0.
   !--------------------------------------------------------------------
   use util ! provides error
   use endf ! provides endf routines and variables
   ! externals
   integer::idis
   real(kr)::e,enext,sig(10)
   ! internals
   integer::nsig,mf,mt,nb,nw,iz
   real(kr)::s
   real(kr)::asig(350)
   save nsig,asig
   real(kr),parameter::zero=0

   !--initialize
   if (e.eq.zero) then
      nsig=npend
      mf=3
      if (mfd.eq.13.or.mfd.eq.17) mf=13
      mt=0
      if (mtd.le.200) mt=mtd
      if (mtd.eq.207) mt=mtd
      if (mtd.eq.261) mt=mtd
      if (mtd.ge.600.and.mtd.le.699) mt=mtd
      if (mtd.ge.700.and.mtd.le.799) mt=mtd
      if (mtd.ge.800.and.mtd.le.891) mt=mtd
      if (mtd.eq.251.or.mtd.eq.252.or.mtd.eq.253) mt=2
      if (mt.eq.0) call error('egtsig','mt=0.',' ')
      call findf(matd,mf,mt,nsig)
      nw=npage+50
      call contio(nsig,0,0,asig,nb,nw)
      call gety1(e,enext,idis,s,nsig,asig)

   !--retrieve point cross sections.
   else
      call gety1(e,enext,idis,s,nsig,asig)
      do iz=1,nsigz
         sig(iz)=s
      enddo
   endif
   return
   end subroutine egtsig

   subroutine efacphi(l,rho,phi)
   !-------------------------------------------------------------------
   ! Calculates phase shift.
   !-------------------------------------------------------------------
   ! externals
   integer::l
   real(kr)::rho,phi
   ! internals
   real(kr)::r2,r4,top,bot
   real(kr),parameter::test=1.e-6_kr

   r2=rho*rho
   if (l.eq.0) then
      phi=rho
   else if (l.eq.1) then
      phi=rho-atan(rho)
   else if (l.eq.2)then
      phi=rho-atan(3*rho/(3-r2))
      if ((phi/rho).lt.test) phi=0
   else if (l.eq.3) then
      phi=rho-atan((15*rho-rho*r2)/(15-6*r2))
      if ((phi/rho).lt.test) phi=0
   else
      r4=r2*r2
      top=105*rho-10*r2*rho
      bot=105-45*r2+r4
      phi=rho-atan(top/bot)
      if ((phi/rho).lt.test) phi=0
   endif
   return
   end subroutine efacphi

   subroutine efacts (l,rho,se,pe)
   !-------------------------------------------------------------------
   ! Calculates penetration and shift factors
   !-------------------------------------------------------------------
   ! externals
   integer::l
   real(kr)::rho,se,pe
   ! internals
   real(kr)::den,r2,r4,r6,r8

   r2=rho*rho
   if (l.eq.0) then
      se=0
      pe=rho
   else if (l.eq.1) then
      den=1+r2
      pe=r2*rho/den
      se=-1/den
   else if (l.eq.2) then
      r4=r2*r2
      den=3*r2+r4+9
      pe=r4*rho/den
      se=-(18+3*r2)/den
   else if (l.eq.3) then
      r4=r2*r2
      r6=r4*r2
      den=225+45*r2+6*r4+r6
      pe=r6*rho/den
      se=-(675+90*r2+6*r4)/den
   else if (l.eq.4) then
      r4=r2*r2
      r6=r4*r2
      r8=r4*r4
      den=11025+1575*r2+135*r4+10*r6+r8
      pe=r8*rho/den
      se=-(44100+4725*r2+270*r4+10*r6)/den
   endif
   return
   end subroutine efacts

   subroutine eunfac(l,rho,rhoc,amun,vl,ps)
   !-------------------------------------------------------------------
   ! Calculates the penetrability factor (vl) and phase shift (ps).
   !-------------------------------------------------------------------
   ! externals
   integer::l
   real(kr)::rho,rhoc,amun,vl,ps
   ! internals
   real(kr)::r2,r4

   r2=rho*rho
   if (l.eq.0) then
      vl=amun
      ps=rhoc
   else if (l.eq.1) then
      vl=amun*r2/(1+r2)
      ps=rhoc-atan(rhoc)
   else if (l.eq.2) then
      r4=r2*r2
      vl=amun*r4/(9+3*r2+r4)
      ps=rhoc-atan(3*rhoc/(3-rhoc*rhoc))
   endif
   return
   end subroutine eunfac

   subroutine egnrl(galpha,gbeta,gamma,mu,nu,lamda,s,df,id)
   !-------------------------------------------------------------------
   ! Calculates fluctuation integrals for unresolved resonances.
   !-------------------------------------------------------------------
   ! externals
   integer::mu,nu,lamda,id
   real(kr)::galpha,gbeta,gamma,s,df
   ! internals
   integer::j,k,l
   real(kr)::xj
   real(kr),dimension(10,4)::qw=reshape((/&
     1.1120413e-1_kr,2.3546798e-1_kr,2.8440987e-1_kr,&
     2.2419127e-1_kr,0.10967668e0_kr,.030493789e0_kr,&
     0.0042930874e0_kr,2.5827047e-4_kr,4.9031965e-6_kr,&
     1.4079206e-8_kr,0.033773418e0_kr,0.079932171e0_kr,&
     0.12835937e0_kr,0.17652616e0_kr,0.21347043e0_kr,&
     0.21154965e0_kr,0.13365186e0_kr,0.022630659e0_kr,&
     1.6313638e-5_kr,2.745383e-31_kr,3.3376214e-4_kr,&
     0.018506108e0_kr,0.12309946e0_kr,0.29918923e0_kr,&
     0.33431475e0_kr,0.17766657e0_kr,0.042695894e0_kr,&
     4.0760575e-3_kr,1.1766115e-4_kr,5.0989546e-7_kr,&
     1.7623788e-3_kr,0.021517749e0_kr,0.080979849e0_kr,&
     0.18797998e0_kr,0.30156335e0_kr,0.29616091e0_kr,&
     0.10775649e0_kr,2.5171914e-3_kr,8.9630388e-10_kr,&
     0.e0_kr/),(/10,4/))
   real(kr),dimension(10,4)::qp=reshape((/&
     3.0013465e-3_kr,7.8592886e-2_kr,4.3282415e-1_kr,&
     1.3345267e0_kr,3.0481846e0_kr,5.8263198e0_kr,&
     9.9452656e0_kr,1.5782128e1_kr,23.996824e0_kr,&
     36.216208e0_kr,1.3219203e-2_kr,7.2349624e-2_kr,&
     0.19089473e0_kr,0.39528842e0_kr,0.74083443e0_kr,&
     1.3498293e0_kr,2.5297983e0_kr,5.2384894e0_kr,&
     13.821772e0_kr,75.647525e0_kr,1.0004488e-3_kr,&
     0.026197629e0_kr,0.14427472e0_kr,0.44484223e0_kr,&
     1.0160615e0_kr,1.9421066e0_kr,3.3150885e0_kr,&
     5.2607092e0_kr,7.9989414e0_kr,12.072069e0_kr,&
     0.013219203e0_kr,0.072349624e0_kr,0.19089473e0_kr,&
     0.39528842e0_kr,0.74083443e0_kr,1.3498293e0_kr,&
     2.5297983e0_kr,5.2384894e0_kr,13.821772e0_kr,&
     75.647525e0_kr/),(/10,4/))
   real(kr),parameter::zero=0

   s=0
   if (galpha.le.zero) return
   if (gamma.le.zero) return
   if (gbeta.lt.zero) return
   if (gbeta.gt.zero.and.df.lt.zero) return

   if (gbeta.eq.zero.and.df.eq.zero) then
      if (id.eq.1) then
         do j=1,10
            s=s+qw(j,mu)*qp(j,mu)*qp(j,mu)/(galpha*qp(j,mu)+gamma)
         enddo
      else if (id.eq.2) then
         do j=1,10
            s=s+qw(j,mu)*qp(j,mu)/(galpha*qp(j,mu)+gamma)
         enddo
      endif
      return
   endif

   if (gbeta.eq.zero.and.df.gt.zero) then
      if (id.eq.1) then
         do j=1,10
            xj=qp(j,mu)
            do k=1,10
               s=s+qw(j,mu)*qw(k,lamda)*xj*xj/(galpha*xj+gamma&
                 +df*qp(k,lamda))
            enddo
         enddo
      else if (id.eq.2) then
         do j=1,10
            xj=qp(j,mu)
            do k=1,10
               s=s+qw(j,mu)*qw(k,lamda)*xj/(galpha*xj+gamma&
                 +df*qp(k,lamda))
            enddo
         enddo
      endif
      return
   endif

   if (gbeta.gt.zero.and.df.eq.0) then
      if (id.eq.1) then
         do j=1,10
            xj=qp(j,mu)
            do k=1,10
               s=s+qw(j,mu)*qw(k,nu)*xj*xj/(galpha*xj&
                 +gbeta*qp(k,nu)+gamma)
            enddo
         enddo
      else if (id.eq.2) then
         do j=1,10
            xj=qp(j,mu)
            do k=1,10
               s=s+qw(j,mu)*qw(k,nu)*xj/(galpha*xj&
                 +gbeta*qp(k,nu)+gamma)
            enddo
         enddo
      else if (id.eq.3) then
         do j=1,10
            do k=1,10
               s=s+qw(j,mu)*qw(k,nu)*qp(j,mu)*qp(k,nu)&
                 /(galpha*qp(j,mu)+gbeta*qp(k,nu)+gamma)
            enddo
         enddo
      endif
      return
   endif

   if (gbeta.gt.zero.and.df.gt.zero) then
      if (id.eq.1) then
         do j=1,10
            xj=qp(j,mu)
            do k=1,10
               do l=1,10
                  s=s+qw(j,mu)*qw(k,nu)*qw(l,lamda)*xj*xj&
                    /(galpha*xj+gbeta*qp(k,nu)+gamma&
                    +df*qp(l,lamda))
               enddo
            enddo
         enddo
      else if (id.eq.2) then
         do j=1,10
            do k=1,10
               do l=1,10
                  s=s+qw(j,mu)*qw(k,nu)*qw(l,lamda)*qp(j,mu)/&
                    (galpha*qp(j,mu)+gbeta*qp(k,nu)+gamma&
                    +df*qp(l,lamda))
               enddo
            enddo
         enddo
      else if (id.eq.3) then
         do j=1,10
            do k=1,10
               do l=1,10
                  s=s+qw(j,mu)*qw(k,nu)*qw(l,lamda)*qp(j,mu)&
                    *qp(k,nu)/(galpha*qp(j,mu)+gbeta*qp(k,nu)&
                    +gamma+df*qp(l,lamda))
               enddo
            enddo
         enddo
      endif
      return
   endif
   return
   end subroutine egnrl

   subroutine efrobns(a,b,c,d)
   !-------------------------------------------------------------------
   ! This subroutine inverts a complex matrix with real and imaginary
   ! parts a and b and gives c and d the real and imaginary parts of
   ! the inverse. Frobenius-Schur method of inversion.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::a(3,3),b(3,3),c(3,3),d(3,3),q(3,3)
   ! internals
   integer::i,j,ind

   do i=1,3
      do j=1,3
         c(i,j)=a(i,j)
      enddo
   enddo
   call ethrinv(a,3,ind)
   if (ind.ne.1) then
      call eabcmat(a,b,q)
      call eabcmat(b,q,d)
      do i=1,3
         do j=1,3
            c(i,j)=c(i,j)+d(i,j)
         enddo
      enddo
      call ethrinv(c,3,ind)
      call eabcmat(q,c,d)
      do i=1,3
         do j=1,3
            d(i,j)=-d(i,j)
         enddo
      enddo
   endif
   return
   end subroutine efrobns

   subroutine ethrinv(d,n,kimerr)
   !-------------------------------------------------------------------
   ! Inverts symmetric matrix (d(i,j),j=1,n,i=1,j)
   !-------------------------------------------------------------------
   ! externals
   integer::n,kimerr
   real(kr)::d(3,3)
   ! internals
   integer::i,j,lr
   real(kr)::fooey
   real(kr)::s(3)
   real(kr),parameter::zero=0
   real(kr),parameter::uno=1

   kimerr=0
   do j=1,n
      do i=1,j
         d(i,j)=-d(i,j)
         d(j,i)=d(i,j)
      enddo
      d(j,j)=uno+d(j,j)
   enddo
   do lr=1,n
      fooey=uno-d(lr,lr)
      if (fooey.eq.zero) then
         kimerr=1
         return
      endif
      d(lr,lr)=uno/fooey
      do j=1,n
         s(j)=d(lr,j)
         if (j.ne.lr) then
            d(j,lr)=d(j,lr)*d(lr,lr)
            d(lr,j)=d(j,lr)
         endif
      enddo
      do j=1,n
         if (j.ne.lr) then
            do i=1,j
               if (i.ne.lr) then
                  d(i,j)=d(i,j)+d(i,lr)*s(j)
                     d(j,i)=d(i,j)
               endif
            enddo
         endif
      enddo
   enddo
   return
   end subroutine ethrinv

   subroutine eabcmat(a,b,c)
   !-------------------------------------------------------------------
   ! Routine to do a matrix multiplication
   !-------------------------------------------------------------------
   ! externals
   real(kr)::a(3,3),b(3,3),c(3,3)
   ! internals
   integer::i,j,k

   do i=1,3
      do j=1,3
         c(i,j)=0
         do k=1,3
            c(i,j)=c(i,j)+a(i,k)*b(k,j)
         enddo
      enddo
   enddo
   return
   end subroutine eabcmat

   real(kr) function cleb(i1,i2,i3)
   !-------------------------------------------------------------------
   !  cleb = Clebsch-Gordan coefficient
   !-------------------------------------------------------------------
   ! externals
   integer::i1,i2,i3
   ! internals
   integer::n1,n2,n3,n4,it,nept,is,ia,ib,ic,id
   real(kr)::arg,z1,d123,signx
   real(kr),parameter::fac(101)=(/&
     1.0e0_kr,1.0e0_kr,2.0e0_kr,6.0e0_kr,2.4e0_kr,1.2e0_kr,7.2e0_kr,&
     5.04e0_kr,4.032e0_kr,3.6288e0_kr,3.6288e0_kr,3.99168e0_kr,&
     4.790016e0_kr,6.2270208e0_kr,8.7178291e0_kr,1.3076744e0_kr,&
     2.0922790e0_kr,3.5568743e0_kr,6.4023737e0_kr,1.2164510e0_kr,&
     2.4329020e0_kr,5.1090942e0_kr,1.1240007e0_kr,2.5852017e0_kr,&
     6.2044840e0_kr,1.5511210e0_kr,4.0329146e0_kr,1.0888869e0_kr,&
     3.0488834e0_kr,8.8417620e0_kr,2.6525286e0_kr,8.2228387e0_kr,&
     2.6313084e0_kr,8.6833176e0_kr,2.9523280e0_kr,1.0333148e0_kr,&
     3.7199333e0_kr,1.3763753e0_kr,5.2302262e0_kr,2.0397882e0_kr,&
     8.1591528e0_kr,3.3452527e0_kr,1.4050061e0_kr,6.0415263e0_kr,&
     2.6582716e0_kr,1.1962222e0_kr,5.5026222e0_kr,2.5862324e0_kr,&
     1.2413916e0_kr,6.0828186e0_kr,3.0414093e0_kr,1.5511188e0_kr,&
     8.0658175e0_kr,4.2748833e0_kr,2.3084370e0_kr,1.2696403e0_kr,&
     7.1099859e0_kr,4.0526920e0_kr,2.3505613e0_kr,1.3868312e0_kr,&
     8.3209871e0_kr,5.0758021e0_kr,3.1469973e0_kr,1.9826083e0_kr,&
     1.2688693e0_kr,8.2476506e0_kr,5.4434494e0_kr,3.6471111e0_kr,&
     2.4800355e0_kr,1.7112245e0_kr,1.1978572e0_kr,8.5047859e0_kr,&
     6.1234458e0_kr,4.4701155e0_kr,3.3078854e0_kr,2.4809141e0_kr,&
     1.8854947e0_kr,1.4518309e0_kr,1.1324281e0_kr,8.9461821e0_kr,&
     7.1569457e0_kr,5.7971260e0_kr,4.7536433e0_kr,3.9455240e0_kr,&
     3.3142401e0_kr,2.8171041e0_kr,2.4227095e0_kr,2.1077573e0_kr,&
     1.8548264e0_kr,1.6507955e0_kr,1.4857160e0_kr,1.3520015e0_kr,&
     1.2438414e0_kr,1.1567725e0_kr,1.0873662e0_kr,1.0329978e0_kr,&
     9.9167793e0_kr,9.6192760e0_kr,9.4268904e0_kr,9.3326215e0_kr,&
     9.3326215e0_kr/)
   integer,parameter::nfac(101)=(/&
     0,0,0,0,1,2,2,3,4,5,6,7,8,9,10,12,13,14,&
     15,17,18,19,21,22,23,25,26,28,29,30,32,33,35,36,38,40,41,43,44,46,&
     47,49,51,52,54,56,57,59,61,62,64,66,67,69,71,73,74,76,78,80,81,83,&
     85,87,89,90,92,94,96,98,100,101,103,105,107,109,111,113,115,116,&
     118,120,122,124,126,128,130,132,134,136,138,140,142,144,146,148,&
     149,151,153,155,157/)

   cleb=0
   n1=i1+i2-i3+1
   if (n1.le.0) go to 99
   n2=i1-i2+i3+1
   if (n2.le.0) go to 99
   n3=-i1+i2+i3+1
   if (n3.le.0) go to 99
   it=i1+i2+i3
   if (mod(it,2).ne.0) GO TO 99
   n4=it+2
   nept=nfac(n1)+nfac(n2)+nfac(n3)-nfac(n4)
   if (nept.lt.33) go to 50
   go to 99
  50 arg=fac(n1)*fac(n2)*fac(n3)/fac(n4)
   z1=arg*10**nept
   d123=sqrt(z1)
   is=it/2
   signx=1
   if (mod(is+i3,2).eq.1) signx=-1
   ia=is+1
   ib=is-i1+1
   ic=is-i2+1
   id=is-i3+1
   nept=nfac(ia)-nfac(ib)-nfac(ic)-nfac(id)
   arg=fac(ia)/(fac(ib)*fac(ic)*fac(id))
   z1=2*i3+1
   cleb=signx*sqrt(Z1)*d123*arg*10**nept
  99 return
   end function cleb

   subroutine ngchk
   !
   !-------------------------------------------------------------------
   !  routine to read through the input ngout tape which may have data
   !  for multiple materials, multiple temperatures, Pn moments and
   !  multiple sigma-0 values and extract the materials and temperature
   !  of interest, keeping only the infinitely dilute cross section
   !  data and the p0 & p1 moments.
   !
   !  this "new" ngout tape will be assigned as scratch nscr5 (=18) and
   !  have the same mode (ascii or binary) as the original ngout tape.
   !
   !  in addition to the standard mf1/mt451 section we write out all
   !  mf3, mf5, mf6 and mf8 sections from the input gendf tape.
   !
   !  note that if multiple materials are written to the condensed
   !  gendf tape (i.e., nmt1>0), they may not appear in increasing
   !  mat order.  subsequent coding that reads/searches nscr5 has
   !  been upgraded to always search forward after rewinding the file.
   !-------------------------------------------------------------------
   !
   ! externals
   use mainio ! provides nsysi,nsyso,nsyse
   use util   ! provides timer,openz,error,repoz,closz,sigfig
   use endf   ! provides endf routines and variables

   character(70)::strng
   integer::i,i1,i2,ig,ii,iloop,j,k,kk,lenscrl,lgscr,mloop
   integer::mftest
   integer::ns0,ntw,nng,ngg,nwl,newnwl
   integer::nl,nlnew,nz,nznew,lrflag,ng,ng2,mfnow
   integer::nt,ntwds
   integer::matds,nb,nbsave,nw,nwsave
   real(kr),dimension(17)::t
   real(kr),dimension(6)::c1
   real(kr),dimension(:),allocatable::gscr,scr1,scrl
   integer,dimension(:),allocatable::matsofar

   matds=matd
   if (nmt1.gt.0) then
      if (allocated(matsofar)) deallocate(matsofar)
      allocate(matsofar(nmt1+1))
      matsofar(1:nmt1+1)=0
   endif

   nscr5=18
   if (ngout.lt.0) nscr5=-18
   call openz(nscr5,1)

   !--first verify that this is a gendf-formatted tape, then
   !  look for the user specified material, matd.
   call repoz(ngout)
   nsh=0
   iloop=0
   mloop=0
   call tpidio(ngout,nscr5,0,t,nt,ntwds)
  100 continue
   iloop=iloop+1
   call contio(ngout,0,0,c1,nb,nw)
   if (iloop.eq.1.and.nint(c1(5)).ne.-1) then
      write(strng,'("ngout = ",i2," is not a gendf tape")')ngout
      call error('ngchk',strng,'')
   endif
   if (math.eq.-1) then
      write(strng,'("can''t find matd ",i4," on the gendf tape")')matd
      call error('ngchk',strng,'')
   endif
   if (math.eq.0) goto 100
   if (math.ne.matd) then
      call tomend(ngout,0,0,t)
      iloop=0
      goto 100
   endif

   !--now look for user requested temperature ... if the value read
   !  from ngout is within 0.1 degK of tempin, for temperatures less
   !  than 10,000K, or within 0.9999*tempin to 1.0001*tempin for
   !  higher temperatures, assume we've found what the user wanted.
   if (allocated(scr1)) deallocate(scr1)
   allocate(scr1(npage+50))
  200 continue
   if (math.eq.-1) then
      write(strng,'("can''t find tempin = ",1pe10.4,&
            &"K on the gendf tape")')tempin
      call error('ngchk',strng,'')
   endif
   call listio(ngout,0,0,scr1(1),nb,nw)
   nbsave=nb
   nwsave=nw
   if (tempin.eq.0 .and. scr1(1).le.0.1) goto 300
   ! modified (DLA, IAEA, 1 Dec 2026): the head record of the next
   ! temperature is read in both branches (it was not for tempin>=1e4)
   ! and the search stops at the end of the material (it went on into
   ! the next material on the tape)
   if ((tempin.lt.1.e4 .and. abs(tempin-scr1(1)).gt.0.1) .or. &
       (tempin.ge.1.e4 .and. &
       ((scr1(1)/tempin).lt.0.9999 .or. &
        (scr1(1)/tempin).gt.1.0001))) then
      call tomend(ngout,0,0,c1)
      call contio(ngout,0,0,c1,nb,nw)
      if (math.ne.matd.and.math.ne.-1) then
         write(strng,'("can''t find tempin = ",1pe10.4,&
               &"K for mat ",i4," on the gendf tape")') tempin,matd
         call error('ngchk',strng,'')
      endif
      goto 200
   endif

   !--found material and temperature, now want to create a new gendf
   !  tape with just this material, just this temperature, just the
   !  infinitely dilute sig0 data and just the p0 and p1 data.
  300 continue
   ns0=nint(c1(4))
   ntw=nint(c1(6))
   if (ns0.ne.1) c1(4)=1
   nsh=1
   call contio(0,nscr5,0,c1,nb,nw)
   nng=nint(scr1(3))
   ngg=nint(scr1(4))
   nwl=nint(scr1(5))
   newnwl=nint(c1(4))+nint(c1(6))+nng+2
   if (ngg.ne.0) scr1(4)=0
   if (newnwl.ne.nwl)scr1(5)=newnwl
   if (allocated(scrl)) deallocate(scrl)
   allocate(scrl(nwl+6))
   scrl(1:nwsave)=scr1(1:nwsave)
   i=1
   if (nbsave.ne.0) then
      nb=nbsave
      nw=nwsave
      do while (nb.ne.0)
         i=i+nw
         call moreio(ngout,0,0,scr1(1),nb,nw)
         scrl(i:i-1+nw)=scr1(1:nw)
      enddo
   endif

   if (allocated(gscr)) deallocate(gscr)
   lgscr=newnwl+6
   allocate(gscr(lgscr))
   gscr(1:6)=scrl(1:6)                                 !list header
   gscr(7:6+ntw)=scrl(7:6+ntw)                         !title words
   gscr(7+ntw)=scrl(7+ntw)                             !first sig-0 only
   ! (DLA, IAEA, 1 Dec 2026) the first sigma-0 must be the infinite
   ! dilution one (errorr uses infinitely dilute cross sections)
   if (scrl(7+ntw).lt.1.e8_kr) then
      write(strng,'(''first sigma0 on the gendf tape ='',1p,e10.3,&
        &'' (not infinite)'')') scrl(7+ntw)
      call error('ngchk',strng,'put the infinite dilution first in groupr')
   endif
   gscr(8+ntw:8+ntw+nng)=scrl(7+ntw+ns0:7+ntw+ns0+nng) !n-group e mesh
   gscr(9+ntw+nng)=0                                   !no g-group mesh
   call listio(0,nscr5,0,gscr(1),nb,nw)
   i=1
   do while (nb.ne.0)
      i=i+nw
      call moreio(0,nscr5,0,gscr(i),nb,nw)
   enddo
   call afend(nscr5,0)            !mf1/mt451 done, but no send card used

   call contio(ngout,0,0,c1,nb,nw) !read mf1/mt451 fend record
   call contio(ngout,0,0,c1,nb,nw) !first cont record of next mf
   mfnow=mfh

   !--finished with the new mf1/mt451 section, now start looping
   !  over possible mf3, mf5, mf6 and mf8 sections
   mftest=3
  400 continue
   lenscrl=npage+6
   if (allocated(scrl)) deallocate(scrl)
   allocate(scrl(lenscrl))
   do while (mfnow.eq.mftest)
      nl=nint(c1(3))
      ! legendre order of mf6/mt34 (DLA, IAEA, 1 Dec 2026)
      if (mfnow.eq.6.and.mth.eq.mt34.and.mfcov.eq.34) nlg34=nl-1
      nlnew=nl
      if (nl.gt.1) nlnew=1
      if (nl.gt.1 .and. mfh.ne.3) nlnew=2
      nz=nint(c1(4))
      nznew=1
      lrflag=nint(c1(5))
      ng=nint(c1(6))
      gscr(1:6)=c1(1:6)
      gscr(3)=nlnew
      gscr(4)=nznew
      call contio(0,nscr5,0,gscr(1),nb,nw)
      ig=1
      do while (ig.lt.ng)
         call listio(ngout,0,0,scr1,nb,nw)
         ng2=nint(scr1(3))
         nwl=nint(scr1(5))+6
         ig=nint(scr1(6))
         if (nb.eq.0) then
            scrl(1:nwl)=scr1(1:nwl)
         else
            if (nwl.gt.lenscrl) then
               deallocate(scrl)
               lenscrl=nwl
               allocate(scrl(lenscrl))
            endif
            scrl(1:nw)=scr1(1:nw)
            i1=1
            i2=nw
            do while (nb.ne.0)
               call moreio(ngout,0,0,scr1,nb,nw)
               i1=i2+1
               i2=i2+nw
               scrl(i1:i2)=scr1(1:nw)
            enddo
         endif
         newnwl=nlnew*nznew*ng2
         if ((newnwl+6).gt.lgscr) then
            deallocate(gscr)
            lgscr=newnwl+6
            allocate(gscr(lgscr))
         endif
         gscr(1:6)=scrl(1:6)
         if (nint(gscr(5)).ne.newnwl) gscr(5)=newnwl
         j=6
         do ii=7,nwl,nl*nz
            do kk=1,nlnew
               j=j+1
               k=ii+kk-1
               gscr(j)=scrl(k)
            enddo
         enddo
         call listio(0,nscr5,0,gscr,nb,nw)
         i1=1
         do while (nb.ne.0)
            i1=i1+nw
            call moreio(0,nscr5,0,gscr(i1),nb,nw)
         enddo
      enddo
      call asend(nscr5,0)
      call contio(ngout,0,0,scr1,nb,nw) !should be send
      if (mfh.ne.mfnow.or.mth.ne.0) then
         call error('ngchk','ngout records out of order','')
      endif
      call contio(ngout,0,0,c1,nb,nw) !next mf/mt
      mfnow=mfh
   enddo

   !-- finished with mf3, moving on ...
   if (mftest.lt.5) then
      mftest=5
      goto 400
   endif

   !-- finished with mf3 & mf5, moving on ...
   if (mftest.lt.6) then
      mftest=6
      goto 400
   endif

   !-- finished with mf3, mf5 & mf6, moving on ...
   if (mftest.lt.8) then
      mftest=8
      goto 400
   endif

   !-- finished with all relevant mf's for this material ...
   !   -  write material end record on the condensed GENDF tape
   call amend(nscr5,0)

   if (nmt1.ne.0) then
   !-- rewind the input GENDF tape
      call repoz(ngout)
  500 continue
      mloop=mloop+1
      matsofar(mloop)=matd
      if (mloop.le.nmt1) then
      !-- check nmt1 list for more materials ... but don't process
      !   any matn more than once.
         matd=mats(mloop)
         do i=1,mloop
            if (matd.eq.matsofar(i))goto 500
         enddo
         iloop=0
         call tpidio(ngout,0,0,t,nt,ntwds)
         goto 100
      endif
   endif

   !-- all done ...
   !   - restore original matd
   !   - write tape end record
   matd=matds
   call atend(nscr5,0)

   !-- rewind the original and condensed gendf tapes
   call repoz(ngout)
   call repoz(nscr5)

   !-- deallocate scratch arrays
   deallocate(scr1)
   deallocate(scrl)
   deallocate(gscr)
   if (allocated(matsofar)) deallocate(matsofar)

   return
   end subroutine ngchk

end module errorm
