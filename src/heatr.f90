module heatm
   ! provides heatr for NJOY2016
   use locale
   implicit none
   private
   public heatr

   ! global variables

   ! units for heatr
   integer::nendf,nin,nout,nplot

   ! heatr global parameters
   integer,parameter::nbuf=1000
   integer,parameter::nqamax=30
   integer,parameter::ilmax=200
   ! largest number of sections known 269, JENDL-5 As-72 (320 before)
   ! (DLA, IAEA, 31 Dec 2026)
   integer,parameter::maxmf6=600

   ! global variables
   integer::matd,mgam,npk,mtp(50),nqa,mta(nqamax),mt303,mt19
   integer,parameter::maxmf5=500
   integer,parameter::nrmax=2000
   integer::nrt
   real(kr)::ert(nrmax),rrt(nrmax)
   ! mean-energy factor of the generated recoil, for the upper
   ! kinematic limit (DLA, IAEA, 18 Dec 2026)
   real(kr)::het(nrmax)
   ! recoil of the mt5 residuals without distribution
   ! (IAEA, D. Lopez Aldama, dlopezaldama@gmail.com, 6 Oct 2026)
   integer::n5t
   ! the table has every node of the grid above the mt5 threshold: its
   ! size is not limited to nrmax (DLA, IAEA, 22 Dec 2026)
   real(kr),dimension(:),allocatable::e5t,d5t,h5t
   ! nodes of the grid of the pendf tape (hinit), for mt5tab
   ! (DLA, IAEA, 22 Dec 2026)
   integer::ngr=0
   real(kr),dimension(:),allocatable::egr
   ! common grid of the output tape (DLA, IAEA, 23 Dec 2026).  tolgr>0
   ! (card 2): heatr adds nodes to the grid of the input tape and
   ! writes every MF3 section of the temperature on the same grid.
   ! egt: nodes of the tape, then the grid heatr computes on (hcand);
   ! kgr(i) = 0 node of the tape, 1 point of the subdivision, 2 energy
   ! of the evaluation; ecn: energies of the evaluation (hstru);
   ! thgr: thresholds of the reactions; stgr: widest interval ratio
   real(kr)::tolgr=0
   integer::ngt=0,ngc=0
   ! second pass of the common grid (hpas2): lpas2 is true while it
   ! runs.  Results of the first pass that do not depend on the grid
   ! are kept for it: the tables of oprtab (nopc tables, packed in
   ! topc) and the damage of the tables of File 5 computed by conbar
   ! (pairs incident energy, damage in the order they were computed,
   ! by reaction, packed in trpc; krpc = 1 keeping, 2 giving back).
   ! (DLA, IAEA, 23 Dec 2026)
   logical::lpas2=.false.
   integer,parameter::nopmx=1000
   integer::nopc=0,ntopc=0
   integer::mtopc(nopmx),idopc(nopmx),nropc(nopmx),ioopc(nopmx)
   real(kr),dimension(:),allocatable::topc
   integer,parameter::nrpmx=1000
   integer::nrpc=0,ntrpc=0,irpc=0,jrpc=0,krpc=0
   integer::mtrpc(nrpmx),iorpc(nrpmx),nvrpc(nrpmx)
   real(kr),dimension(:),allocatable::trpc
   real(kr),dimension(:),allocatable::egt,ecn
   ! etp: nodes of the pendf tape, kept to know which side of a step a
   ! node is (lowsid) (DLA, IAEA, 24 Dec 2026)
   real(kr),dimension(:),allocatable::etp
   integer::ntp=0
   ! edk: energies on the two sides of a discontinuity of a table of
   ! the evaluation (repeated energy; table that starts or ends with
   ! a value different from zero inside the grid): always kept
   ! (kgr = 4)
   integer::ndk=0
   real(kr),dimension(:),allocatable::edk
   ! ranges of incident energy where a cross section is zero, from the
   ! pendf tape (hzero; key kzr = mt) and, for the photons with a
   ! continuous spectrum, from Files 13 and 12 (tab1x; mt+1000 and
   ! mt+2000).  A step of a yield, of a multiplicity or of a spectrum
   ! where its cross section is zero changes nothing: its lower side
   ! is not added to the grid (lzst); nzs counts them
   ! (DLA, IAEA, 30 Dec 2026)
   integer::nzr=0,nzs=0,kzr0=0
   integer,dimension(:),allocatable::kzr
   real(kr),dimension(:),allocatable::zra,zrb
   logical::lz1=.false.,lzin=.false.
   real(kr)::zr1=0,zr2=0
   ! ecpl: mean laboratory energy of the charged particle of a discrete
   ! level at the last energy of disbar (ebar is zero for these: the
   ! particle is deposited locally); a test quantity of hsel
   real(kr)::ecpl=0
   ! ebl6: mean energy of a product of File 6 interpolated lin-lin
   ! between the incident energies of its tables, as acer does for the
   ! heating of the particle blocks (-1: not set); a test quantity of
   ! hsel (DLA, IAEA, 23 Dec 2026)
   real(kr)::ebl6=-1
   integer,dimension(:),allocatable::kgr
   real(kr)::elgr,ehgr,thgr(999)
   real(kr),parameter::stgr=1.01e0_kr
   ! model between two computed nodes and selection of the nodes
   ! (DLA, IAEA, 23 Dec 2026).  Each reaction adds to a column of the
   ! records sigma times a factor g (heating per reaction ...); between
   ! two nodes both are taken linear, so the column is its straight
   ! line minus qmod t (1-t), qmod = sum over the reactions of
   ! (sigma2-sigma1)(g2-g1) (qacc).  tqv: test quantities that are not
   ! columns of the records (1 photon production; 2-6 production of
   ! p, d, t, he3, alpha; 7-11 energy they carry), qtq their term.
   ! nqc: columns modelled (the accumulators at the end of the record
   ! are not); kgr = 3 marks a node of the model (hsel).
   integer,parameter::ntq=11
   integer::nqc=0,npq=0
   logical::lqm=.false.
   real(kr),dimension(:,:),allocatable::qmod,tqv,qtq
   ! (160 = ncrec, words of the scratch records)
   real(kr)::gpq(160),gpt(ntq),spq,cbq(160),dtq(ntq)
   ! nodes of an interval narrower than this are the two sides of a
   ! step: no node is put between them
   ! two sides of a step: one unit of the last digit of the tape apart
   ! (1e-9 to 1e-6 of the energy); reconr leaves intervals of 1e-5 in
   ! narrow resonances, which are intervals as the others
   real(kr),parameter::wstep=2.e-6_kr
   integer::n5mt,mt5l(maxmf5)
   ! File 4 sections and angular tables for the anisotropy correction
   ! of the multi-neutron recoil (anitab, anipz) (DLA, IAEA, Oct 2026)
   integer::n4mt,mt4l(maxmf5)
   integer::n4e,lct4,iso4
   real(kr),dimension(:),allocatable::e4,f14,mu4,w4
   integer,dimension(:),allocatable::law4,k4o,k4n
   ! representation of the File 4 distribution at each energy (for the
   ! evaluation at arbitrary cosines): kind4=1 Legendre (a_l in rp4),
   ! kind4=2 table (mu,f pairs in rp4, panel laws in lp4); s4 = norm
   real(kr),dimension(:),allocatable::rp4,s4
   integer,dimension(:),allocatable::lp4,kind4,r4o,r4n
   ! 64-point Gauss-Legendre rule on (-1,1) for anitab/anipz (DLA, IAEA)
   real(kr),dimension(64),parameter::g64x=(/&
     -9.99305042E-01_kr,-9.96340117E-01_kr,-9.91013371E-01_kr,&
     -9.83336254E-01_kr,-9.73326828E-01_kr,-9.61008800E-01_kr,&
     -9.46411375E-01_kr,-9.29569172E-01_kr,-9.10522137E-01_kr,&
     -8.89315446E-01_kr,-8.65999398E-01_kr,-8.40629296E-01_kr,&
     -8.13265315E-01_kr,-7.83972359E-01_kr,-7.52819907E-01_kr,&
     -7.19881850E-01_kr,-6.85236313E-01_kr,-6.48965471E-01_kr,&
     -6.11155355E-01_kr,-5.71895646E-01_kr,-5.31279464E-01_kr,&
     -4.89403146E-01_kr,-4.46366017E-01_kr,-4.02270158E-01_kr,&
     -3.57220158E-01_kr,-3.11322872E-01_kr,-2.64687162E-01_kr,&
     -2.17423644E-01_kr,-1.69644420E-01_kr,-1.21462819E-01_kr,&
     -7.29931218E-02_kr,-2.43502927E-02_kr, 2.43502927E-02_kr,&
      7.29931218E-02_kr, 1.21462819E-01_kr, 1.69644420E-01_kr,&
      2.17423644E-01_kr, 2.64687162E-01_kr, 3.11322872E-01_kr,&
      3.57220158E-01_kr, 4.02270158E-01_kr, 4.46366017E-01_kr,&
      4.89403146E-01_kr, 5.31279464E-01_kr, 5.71895646E-01_kr,&
      6.11155355E-01_kr, 6.48965471E-01_kr, 6.85236313E-01_kr,&
      7.19881850E-01_kr, 7.52819907E-01_kr, 7.83972359E-01_kr,&
      8.13265315E-01_kr, 8.40629296E-01_kr, 8.65999398E-01_kr,&
      8.89315446E-01_kr, 9.10522137E-01_kr, 9.29569172E-01_kr,&
      9.46411375E-01_kr, 9.61008800E-01_kr, 9.73326828E-01_kr,&
      9.83336254E-01_kr, 9.91013371E-01_kr, 9.96340117E-01_kr,&
      9.99305042E-01_kr/)
   real(kr),dimension(64),parameter::g64w=(/&
      1.78328072E-03_kr, 4.14703326E-03_kr, 6.50445797E-03_kr,&
      8.84675983E-03_kr, 1.11681395E-02_kr, 1.34630479E-02_kr,&
      1.57260305E-02_kr, 1.79517158E-02_kr, 2.01348232E-02_kr,&
      2.22701738E-02_kr, 2.43527026E-02_kr, 2.63774697E-02_kr,&
      2.83396726E-02_kr, 3.02346571E-02_kr, 3.20579284E-02_kr,&
      3.38051618E-02_kr, 3.54722133E-02_kr, 3.70551285E-02_kr,&
      3.85501532E-02_kr, 3.99537411E-02_kr, 4.12625632E-02_kr,&
      4.24735151E-02_kr, 4.35837245E-02_kr, 4.45905582E-02_kr,&
      4.54916279E-02_kr, 4.62847966E-02_kr, 4.69681828E-02_kr,&
      4.75401657E-02_kr, 4.79993886E-02_kr, 4.83447622E-02_kr,&
      4.85754674E-02_kr, 4.86909570E-02_kr, 4.86909570E-02_kr,&
      4.85754674E-02_kr, 4.83447622E-02_kr, 4.79993886E-02_kr,&
      4.75401657E-02_kr, 4.69681828E-02_kr, 4.62847966E-02_kr,&
      4.54916279E-02_kr, 4.45905582E-02_kr, 4.35837245E-02_kr,&
      4.24735151E-02_kr, 4.12625632E-02_kr, 3.99537411E-02_kr,&
      3.85501532E-02_kr, 3.70551285E-02_kr, 3.54722133E-02_kr,&
      3.38051618E-02_kr, 3.20579284E-02_kr, 3.02346571E-02_kr,&
      2.83396726E-02_kr, 2.63774697E-02_kr, 2.43527026E-02_kr,&
      2.22701738E-02_kr, 2.01348232E-02_kr, 1.79517158E-02_kr,&
      1.57260305E-02_kr, 1.34630479E-02_kr, 1.11681395E-02_kr,&
      8.84675983E-03_kr, 6.50445797E-03_kr, 4.14703326E-03_kr,&
      1.78328072E-03_kr/)
   ! 8-point Gauss-Legendre rule on (-1,1): the one rule of this module
   ! for the integrals of the damage function, of the recoil energies
   ! and of the mean momenta over a secondary energy, a cosine or a
   ! photon energy interval (the 64-point rule above is kept where it
   ! was used).  A 4-point rule is left only where nodes are stored
   ! for the recoil convolutions. (DLA, IAEA, 18 Dec 2026)
   integer,parameter::ng8=8
   real(kr),dimension(ng8),parameter::g8x=(/&
     -0.9602898564975362e0_kr,-0.7966664774136267e0_kr,&
     -0.5255324099163290e0_kr,-0.1834346424956498e0_kr,&
      0.1834346424956498e0_kr, 0.5255324099163290e0_kr,&
      0.7966664774136267e0_kr, 0.9602898564975362e0_kr/)
   real(kr),dimension(ng8),parameter::g8w=(/&
      0.1012285362903771e0_kr, 0.2223810344533744e0_kr,&
      0.3137066458778869e0_kr, 0.3626837833783617e0_kr,&
      0.3626837833783617e0_kr, 0.3137066458778869e0_kr,&
      0.2223810344533744e0_kr, 0.1012285362903771e0_kr/)
   integer::ne,kchk,iprint,lqs(nqamax),lprk
   integer::kkerma,mtrec,mtrec1,mtrec2
   real(kr),dimension(:),allocatable::qbar
   real(kr)::qa(nqamax),efirst,elast,za,awr,elist(ilmax)
   real(kr)::break
   real(kr)::qdel,etabmax
   integer::mt103,mt104,mt105,mt106,mt107,mt16
   integer::miss4(500),nmiss4  ! 250 before (DLA, IAEA, 31 Dec 2026)
   integer::i6,mt6(maxmf6),i6g,mt6no(maxmf6),mt6bad(maxmf6)
   integer::i6p,mt6yp(maxmf6)
   ! File 3 and File 12/13 sections (phless)
   ! (DLA, IAEA, 18 Oct 2026)
   integer,parameter::maxphl=1000
   integer::n3d,mt3d(maxphl),ngd,mtgd(maxphl)
   integer::jp,jpn,jpp
   real(kr)::q,zat,awrt,zap,awp
   integer::lct
   integer::idame
   ! mean kinetic energy of the residual nucleus (recoil), per reaction,
   ! from capdam, capmul and disbar (same model as the damage); <0 when
   ! not computed.  kkerma=2 lower limit (DLA, IAEA, 2 Nov 2026)
   real(kr)::erecv,erecm
   ! yield of the File 6 product of the last sixbar call (DLA, IAEA, 17 Dec 2026)
   real(kr)::yp6=0
   ! legendre expansions of File 6 (cm) that become negative: lraw6 asks
   ! h6ddx and h6dis for the value with its sign (see mu6 of getsix);
   ! mtn6,izn6 list the products already reported (DLA, IAEA, 18 Dec 2026)
   logical::lraw6=.false.
   ! part of the value of h6ddx that depends on the secondary energy
   ! only, kept for the cosine loop of mu6 when lcf6 is set: kcf6=0 zero
   ! at every cosine, 1 legendre coefficients cf6(1:ncf6), 2 kalbach
   ! (f0 scf6, r rcf6, slope acf6), 3 not kept (tabulated cosines);
   ! plq6 the legendre polynomials at the 64 cosines of getsix
   ! (speed only: the values are bit by bit those of the 64 calls)
   ! (DLA, IAEA, 24 Dec 2026)
   logical::lcf6=.false.
   integer::kcf6=3,ncf6=0
   real(kr)::cf6(65),scf6,rcf6,acf6
   logical::lplq6=.false.
   real(kr)::plq6(65,64)
   ! one of the two File 4 tables used by hgtfle has negative values
   ! (DLA, IAEA, 20 Dec 2026)
   logical::lnegfl=.false.
   ! rule for the distributions corrected by legfit or legpos, which are
   ! not polynomials (DLA, IAEA, 20 Dec 2026)
   integer,parameter::nqn=200
   real(kr)::xqn(nqn),wqn(nqn)
   ! reaction cross section at the current energy of nheat (DLA, IAEA, 19 Dec 2026)
   real(kr)::xsnow=1
   ! interpolation between the incident energies of a spectrum table:
   ! a lower table whose secondary-energy range is below ubdeg times
   ! the range of the upper table is a degenerate threshold table
   ! (placeholder at the threshold of the reaction); in that interval
   ! the two tables are mixed as they are (DLA, IAEA, 19 Dec 2026)
   real(kr),parameter::ubdeg=0.1_kr
   ! threshold placeholders (mrkchn of endf): threshold of the reaction
   ! being processed (0 = none) and list, for the subsections jmrk of
   ! its File 6, of the incident energies emrk that become that of the
   ! threshold, smrk (mrktab, mrkenr); jmk6 is the subsection of sixbar
   ! (DLA, IAEA, 21 Dec 2026)
   real(kr),parameter::thrwid=1.e-3_kr
   integer,parameter::nmrkmx=2000
   integer::nmrk=0,jmk6=0
   integer::jmrk(nmrkmx)
   real(kr)::e0mk=0,emrk(nmrkmx),smrk(nmrkmx)
   integer,parameter::nn6max=200
   integer::nn6=0
   integer::mtn6(nn6max),izn6(nn6max)
   ! photons lumped in mt3 distributed among the nonelastic reactions
   ! without photon data (gheat): nk9 extra values in the scratch
   ! records (0 = not used) after position kw9, lk9 = option possible
   ! (photons transported, not kkerma=1), eplo-ephi = range of incident
   ! energy with own photon data for each mt (DLA, IAEA, 18 Dec 2026)
   integer::nk9=0,kw9=0
   ! words of the scratch records (was 96: 10 partials; 14 with the
   ! internal ones need 100) (DLA, IAEA, 25 Dec 2026)
   integer,parameter::ncrec=160
   ! internal partials (kkerma>=2): partial kermas that the rules use
   ! and the user did not request; computed, not written to the tape
   ! (DLA, IAEA, 25 Dec 2026)
   integer::nhid=0,mthid(4)
   ! lowest threshold of the reactions that emit a particle after a
   ! neutron ((n,2n), (n,n'x)), 0 if none (gheat; kcons3)
   ! (DLA, IAEA, 25 Dec 2026)
   real(kr)::enx3=0
   ! second block of na9 values after position ka9: the part of each
   ! weight that the reaction must emit as photons (energy balance above
   ! its upper kinematic limit); na9=nk9 when the limits are computed,
   ! 0 otherwise (one factor on the whole weight, as before)
   ! (DLA, IAEA, 24 Dec 2026)
   integer::na9=0,ka9=0
   ! third block of nb9 values after position kb9: the prompt photon
   ! energy of fission (EGP of MF1/MT458 x cross section), given after
   ! the fixed part and before the free part; nb9=nk9 when the limits
   ! are computed and MT458 is given, 0 otherwise
   ! (DLA, IAEA, 24 Dec 2026)
   integer::nb9=0,kb9=0
   ! primary photons of File 6 (discrete e'<0): lpsh6 = their energy is
   ! |e'|+e*awr/(awr+1) (binding part given, JENDL); .false. for the
   ! ENDF/B-VIII.1 convention (|e'| is the photon energy at each incident
   ! energy); npm6 = message given (DLA, IAEA, 18 Dec 2026)
   logical::lpsh6=.true.
   integer::npm6=0
   logical::lk9=.false.
   real(kr)::eplo(999),ephi(999)
   ! kkerma=3: group accumulators stored after the kinematic limits
   ! in each energy record, ngk=18 words: for the groups 1 inelastic
   ! (mt4, 51-91), 2 capture (mt102), 3 (n,xn) (mt16, 17, 37, 152,
   ! 153, 875-891), 4 nonelastic (all but mt2): balance, lower and
   ! upper kinematic limit; then the cross sections of the reactions
   ! with charged particles and of all the nonelastic reactions; then
   ! the photon energy of the groups 1-3 and of the mt3 photons.
   ! lgph: photon data given for the group (4: photons lumped in mt3)
   ! (DLA, IAEA, 2 Nov 2026)
   integer::ngk
   logical::lgph(4)
   integer::ncap3(4)
   real(kr)::rcap3,ecap3,dcap3
   ! kkerma=3 diagnostic by energy band (first temperature): energy
   ! removed above the kinematic upper limit per group, group balance,
   ! mt301 and mt443 integrals (DLA, IAEA, 4 Nov 2026)
   integer,parameter::nbd3=8
   real(kr),dimension(nbd3+1),parameter::eb3=(/0.e0_kr,1.e3_kr,&
     1.e5_kr,1.e6_kr,5.e6_kr,1.e7_kr,1.5e7_kr,2.e7_kr,1.e12_kr/)
   real(kr)::cap3(4,nbd3),bal3(4,nbd3),h3d(2,nbd3)
   real(kr)::ep3,exp3(4),bap3(4),hp3(2)
   integer::ist3
   ! kkerma=3: energy per reaction of a discrete level not emitted as
   ! photons when MF12 gives transition probabilities with LO=2, LG=2
   ! (internal-conversion electrons, X rays and Auger electrons,
   ! deposited locally), computed in hconvr; added to the kinematic
   ! upper limit of the reaction group, not to mt443 (LANL
   ! compatibility) (DLA, IAEA, 3 Nov 2026)
   real(kr)::econv(999)
   integer::nconv3
   real(kr),parameter::ysing=1.01e0_kr
   real(kr)::ebot,etop
   integer::mt458,nply,lfc,ifc1,ifc2,ifc3,ifc4,ifc5,ifc6
   real(kr),dimension(:),allocatable::c458,cpoly,hpoly,afr,anp,agp
   ! fission lower limit: EFR of MT458 up to efrs, above it
   ! efrst-efrslp*(e-efrs) (DLA, IAEA, 16 Oct 2026); efrslp=0.50, a
   ! rounded upper bound of the Madland 2006 slopes (17 Oct 2026)
   real(kr)::efrs,efrst
   real(kr),parameter::efrslp=0.50e0_kr
   ! fission damage: recoil of the fissioning nucleus
   ! (mass awr, charge z) from the emission of one neutron with the
   ! spectrum of the data (LANL convention, File 5), applied in the same
   ! way to File 6 without recoil (neutron subsection only; ternary p,
   ! t, alpha and photons do not contribute).  Fission fragments are
   ! not included.  Table for File 6: ef6, df6 (nf6 points).
   ! (DLA, IAEA, 5 Oct 2026)
   integer::nf6
   real(kr),dimension(:),allocatable::ef6,df6
   real(kr)::emc2,tm,rtm

   ! exact recoil of several independently emitted
   ! particles (fnadd, cvcmp, cvemit, cvdam, dirnod): fine-node buffer,
   ! grid of the compression (cvnb x cvnb bins), azimuths (cvnphi)
   ! (DLA, IAEA, Oct 2026)
   integer,parameter::cvnb=12,cvnphi=16,cvmx=2*cvnb*cvnb
   integer::nfn
   real(kr),dimension(:),allocatable::fnz,fnt,fnw
   ! exact path of tabdmn and anadmn (neutron-only reactions with
   ! Files 4 and 5; set by conbar, never for fission)
   logical::lcvx=.false.
   ! break-up of the residual nucleus (flag LR of File 3): nbk
   ! fragments (charge, mass in neutron masses) set by brkset; lrbk,
   ! qmbk, qibk are LR, QM and QI of the reaction (set by nheat);
   ! lbkc: the residual of the continuum mt91 breaks up (set by
   ! conbar, used by cvdam); ibkm: message given
   ! (DLA, IAEA, 18 Dec 2026)
   integer,parameter::nbkmx=5
   integer::nbk=0,lrbk=0,ibkm=0
   real(kr)::zbk(nbkmx),abk(nbkmx),qmbk=0,qibk=0
   logical::lbkc=.false.
   ! charged particles that the evaluation does not describe, emitted
   ! after the neutrons of the file ((n,np), (n,na), (n,2na), ...):
   ! list, emitter, Q value and Lindhard constants set by cpkset, damage
   ! by cpkdam.  lcpk: cvdam adds their kick at every momentum node of
   ! the neutrons (set by conbar); lcp6: the same in the recoil
   ! generated from the neutron of File 6 (set by nheat; kcp6=1 once
   ! getsix has done it in the current pass)
   ! (DLA, IAEA, 24 Dec 2026)
   ! cvne: bins in the energy of the neutrons for the last momentum of
   ! several neutrons (cpksum)
   logical::lcpk=.false.,lcp6=.false.
   integer::ncpk=0,nncp=0,kcp6=0
   integer,parameter::cvne=16
   real(kr)::zcpk(3),acpk(3),rlcp(4),flcp(4),qcpk=0,zecp=0,aecp=0
   ! lbk6: the two-body recoil of a File 6 reaction breaks up, its
   ! fragments share ebk6 (set by sixbar, used by getsix)
   ! (DLA, IAEA, 19 Dec 2026)
   logical::lbk6=.false.
   real(kr)::ebk6=0

   ! target
   integer::izat

   ! projectile
   integer::izap

contains

   subroutine heatr
   !-------------------------------------------------------------------
   !
   ! Compute heating kerma (kinetic energy release in material)
   ! and radiation damage energy production.
   !
   ! The prompt kerma is computed pointwise on the grid of the
   ! total cross section from the input pendf tape and written
   ! onto the output PENDF tape at infinite dilution using the
   ! 300 series of MT numbers.  All temperatures on the input PENDF
   ! tape for the desired material are processed.  The dictionary
   ! is revised.  Reaction Q values are obtained from the ENDF
   ! tape unless the user enters his own value.  Partial kermas
   ! can be requested for self-shielding calculations or other
   ! purposes.  The code uses the energy balance method where
   ! photon files are available and deposits all photon energy
   ! locally when files are not available.  This assures
   ! consistency between neutron heating and energy deposition by
   ! subsequent photon interactions.  An exception is made for
   ! capture where recoil is computed by momentum conservation.
   ! Photon files are used to estimate the average photon momentum
   ! when available.  A diagnostic message is printed if the
   ! momentum calculation leads to a significant error in
   ! energy conservation.
   ! the reactions that leave an excited residual and
   ! have no photon data (own or lumped) are listed with the photon
   ! energy deposited locally by the energy balance (phless); the
   ! kermas are not changed (DLA, IAEA, 18 Oct 2026).
   !
   ! If desired, the energy-balance kerma factors can be compared
   ! with conservative kinematic limits (set iprint=2).
   ! A plot file for viewr can be automatically prepared.
   !
   ! Damage energy is computed using the Lindhard electronic
   ! screening damage function with a displacement threshold
   ! from a table of default values for important elements
   ! or a value provided by the user.
   !
   !---input specifications (free format)---------------------------
   !
   ! card 1
   !    nendf    unit for endf tape
   !    nin      unit for input pendf tape
   !    nout     unit for output pendf tape
   !    nplot    unit for graphical check output
   ! card 2
   !    matd     material to be processed
   !    npk      number of partial kermas desired (default=0)
   !             (at most 10)
   !    nqa      number of user q values (default=0)
   !    ntemp    number of temperatures to process
   !             (default=0, meaning all on pendf)
   !    local    0/1=gamma rays transported/deposited locally
   !             (default=0)
   !    iprint   print (0 min, 1 max, 2 check) (default=0)
   !    ed       displacement energy for damage
   !             (default from built-in table)
   !    kkerma   total kerma mt301 (default=0); summary for users
   !             (DLA, IAEA, 20 Oct 2026):
   !             0 = energy balance of the evaluation (as LANL);
   !                 it can be negative or below the kinematic
   !                 limits where the evaluation is inconsistent
   !                 (a warning is printed)
   !             1 = kinematic upper limit mt443 (as the LANL
   !                 kinematic kerma), not below the damage mt444
   !                 nor the sum of the partial kermas
   !             2 = energy balance changed as little as possible:
   !                 kept where it is consistent and raised only up
   !                 to the lower limit it violates (lower kinematic
   !                 limits, damage mt444, sum of the partials); the
   !                 upper limit mt443 is not imposed: where photons
   !                 are missing in the evaluation their energy is
   !                 deposited locally (total energy conserved, local
   !                 heating overestimated); for ACE and PURR
   !             3 = kkerma=2 and, for the groups of reactions
   !                 (inelastic mt4/51-91, capture mt102, (n,xn)
   !                 mt16/17/37/152/153/875-891, with or without photon
   !                 data; the nonelastic reactions when the photons
   !                 are lumped in mt3 and the charged-particle
   !                 reactions are below 30 % of the nonelastic cross
   !                 section), mt301 not above the kinematic upper
   !                 limit of the group at every energy: the photon
   !                 energy missing in the evaluation is not deposited
   !                 locally (local heating not overestimated, total
   !                 energy not conserved there; it appears as missing
   !                 photons); the upper limit includes the energy of
   !                 the known internal conversion (mf12 lo=2 lg=2);
   !                 fission, charged-particle reactions, mt5 and
   !                 elastic as kkerma=2; mt443, mt444 not changed;
   !                 with local=1, kkerma=2 is used
   !                 (DLA, IAEA, 2 Nov 2026; groups without photon
   !                 data and conversion 3-4 Nov 2026)
   !             kkerma=1 and 2 correct the heating (mt301) where the
   !             energy balance of the evaluation fails, so that purr,
   !             acer and groupr get the best possible heating
   !             details:
   !             1: mt301=mt443 and mt302, 304, 318, 402 their
   !               kinematic limits (upper bounds, as LANL 2016.80);
   !               for fission (h0=EFR+EGP) and for mt103-107,
   !               continua and multi-particle reactions without
   !               File 6 the limit includes the photon energy, which
   !               is counted twice with photon transport; these
   !               reactions are listed (k1pho) (18 Oct 2026)
   !               mt301 = max(mt443, mt444, sum of the disjoint
   !               partials written) at each energy (20 Oct 2026):
   !               the largest of the kinematic upper limit, the
   !               damage energy and the sum of the partials, so that
   !               mt301 >= mt444 and mt301-mt302-mt318-mt402 >= 0
   !               (purr) where a reaction of the evaluation makes
   !               mt443 too low or negative; mt443 and the partials
   !               are not changed (diagnostics)
   !             2=energy balance made positive and consistent
   !               (DLA, IAEA, 14 Oct 2026): at each energy the
   !               partial kermas are not below their lower kinematic
   !               limits, mt301 is not below its limit, and mt301
   !               minus the partials is not below the limit of the
   !               reactions not requested
   !               (excesses of the partials reduced by one factor
   !               where needed; all at the lower limit where the
   !               balance fails).  Where the balance is consistent it
   !               is kept.  Lower limit of fission: y*EFR (MT458),
   !               continued with -0.50 MeV/MeV where MT458 does not
   !               give EFR decreasing with e (16 Oct 2026); none
   !               without MT458.
   !               Photons given only in mt3 (with mt102 photons) go
   !               to mt304 below the first other nonelastic
   !               threshold (see kcons2)
   !               Lower limit of capture: max(LANL limit e/(a+1),
   !               e/(a+1) + photon recoil kicks of the cascade of
   !               independent photons), from the mt102 photons (mf12)
   !               or the mt3 photons attributed to capture,
   !               the recoil model of mt443/444 (18 Oct 2026)
   !               Lower limit of every other reaction not below its
   !               damage energy (18 Oct 2026): mt301 = max(balance,
   !               sum of the limits) >= max(balance, kinematic
   !               limit, mt444) and each partial >= its damage
   !               (kkerma=1 starts from mt443 and kkerma=2 from the
   !               energy balance; both keep mt301 >= mt444 and
   !               mt301 >= the sum of the disjoint partials)
   !               2 Nov 2026: the lower limit of a reaction without
   !               File 6 is not below the kinetic energy of its residual
   !               nucleus (recoil >= damage), same kinematics as the
   !               damage; File 6 reactions keep h (charged particles
   !               and recoils), as the heating of the acer production
   !               blocks (DLA, IAEA, 2 Nov 2026)
   !             with kkerma=0 a warning is printed where the energy
   !             balance is below the lower kinematic limit (checked
   !             for up to 10 partial kermas)
   !    mtrec    removal of the recoil (residual) subsections given
   !             in MF6, for studies (replaces krecoil).
   !             = 0 : recoils given in MF6 are used; missing ones
   !                   are computed (one-particle recoil with the
   !                   multi-particle correction, mt5 residual model,
   !                   mt102 photon momentum) (default)
   !             0<|mtrec|<1000 : mt=|mtrec|
   !             |mtrec|>1000   : range of mt's [mt1,mt2] with
   !                   |mtrec|=1000*mt1+mt2, 1<=mt1<=mt2<=999
   !             > 0 : the recoils of these mt's are removed and
   !                   computed with the approximations above
   !             < 0 : the recoils of these mt's are removed and not
   !                   computed: no recoil heating and damage for
   !                   these reactions (diagnostic, not physical)
   !             Notes:
   !               - Only MF6 sections are affected.
   !               - Only recoils with zap > 2004 and law /= 4 are
   !                 removed (law=4 recoils are always kept).
   !               - Fission (mt18-21, 38) is never modified; mt18
   !                 is removed from MF6 when jp>0, as before.
   !               - Old krecoil values: 2 -> mtrec=5,
   !                 1 -> mtrec=6999, 3 -> mtrec=1999 (but mt102
   !                 is now included in these ranges).
   !    tolgr    common grid of the output tape (default=0)
   !             (DLA, IAEA, 23 Dec 2026)
   !             = 0 : the output tape keeps the grid of the input
   !                   pendf tape (as before)
   !             > 0 : fractional tolerance, at most 0.1 (0.005 in
   !                   the inputs of the IAEA libraries).  heatr
   !                   adds to the grid of each temperature the
   !                   nodes needed for the heating mt301, the
   !                   kinematic limit mt443 and the damage mt444
   !                   to be linearly interpolable within tolgr,
   !                   also as heating per collision (section /
   !                   total, the form of the ace files), and for
   !                   the quantities that acer tabulates on the
   !                   same grid: the photon production and the
   !                   production and heating of p, d, t, he3 and
   !                   alpha.  The other sections of heatr (the
   !                   partial kermas, mt442, mt445-447) are not
   !                   tested; all are computed at every node.
   !                   Candidates: the energies of the evaluation
   !                   that are not in the grid, the two sides of
   !                   the discontinuities of its tables, the
   !                   onsets of the damage, and points dividing
   !                   the intervals wider than 1 %; only the
   !                   candidates needed are kept.  Every section
   !                   of mf3, mf10, mf13 and mf23 of the temperature
   !                   (the files reconr puts on its grid) is written
   !                   on the common grid (the points of the input
   !                   tape are kept; its sections get the new nodes
   !                   by linear interpolation) and the dictionary is
   !                   corrected; if no node is added the tape is
   !                   written directly.  Every value of the sections
   !                   of heatr is computed at its node.  Run heatr
   !                   after reconr and broadr and before gaspr,
   !                   purr, acer and groupr.
   ! card 3      for npk gt 0 only
   !    mtk      mt numbers for partial kermas desired
   !             total (mt301) will be provided automatically.
   !             partial kerma for reaction mt is mt+300
   !             and may not be properly defined unless
   !             a gamma file for mt is on endf tape.
   !             (mt+300 above 447 is a heating too, e.g. 455
   !             for mt155; values above 999 are not allowed:
   !             mt700-849 are in 403-407, mt875-891 in 316)
   !             (DLA, IAEA, 19 Dec 2026)
   !             special values allowed--
   !               303   non-elastic (all but mt2)
   !               304   inelastic (mt51 thru 91)
   !               316   (n,2n), also given by levels mt875-891
   !               318   fission (mt18 or mt19, 20, 21, 38)
   !               401   disappearance (mt102 thru 120, 155,
   !                     182, 191-193, 197)
   !               442   total photon ev-barns
   !               443   total kinematic kerma (high limit)
   !             damage energy production values--
   !               444   total
   !               445   elastic (mt2)
   !               446   inelastic (mt51 thru 91)
   !               447   disappearance (as 401)
   !          cards 4 and 5 for nqa gt 0 only
   ! card 4
   !    mta      mt numbers for users q values
   ! card 5
   !    qa       user specified q values (ev)
   !               (if qa.ge.99.e6, read in variable qbar
   !                  for this reaction)
   ! card 5a     variable qbar (for reactions with qa flag only)
   !    qbar      tab1 record giving qbar versus e (1000 words max)
   !
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   use mathm ! provides legnod
   use mainio ! provides nsysi,nsyso
   use util   ! provides timer,openz,error,mess,repoz,closz
   use endf   ! provides endf routines and variables
   use physics ! provides amassn,amu,ev,clight
   ! internals
   integer::ntemp,local,npkk,i,nz,j,isave,iz,loc,nzq,nz0
   integer::nscr,nend4,nend6,iold,inew,itemp,idone,nb,nw
   integer::noutr,nsg,nadd
   real(kr)::time,flag
   ! at most npkusr=10 partial kermas (card 2).  npkmax is the
   ! number of words of the records with the kinematic limits and the
   ! groups of kkerma=3 (3*npk+7+ngk = 55 for 10 partials), not a
   ! number of partials; the arrays of mt numbers have 50 words
   ! (DLA, IAEA, Oct 2026).  The limit of 10 is checked when card 2
   ! is read: 11 to 19 partials were accepted and 20 or more
   ! corrupted the memory without a message; the texts said "34
   ! without the kinematic check" (DLA, IAEA, 24 Dec 2026)
   ! 25 Dec 2026: 67 words with the four internal partials of
   ! kkerma>=2 (3*14+7+18); the limit of the user stays at 10
   integer,parameter::npkmax=80
   integer,parameter::npkusr=10
   integer,parameter::mtint(4)=(/302,304,318,402/)
   integer::mtk(2+npkmax)
   real(kr)::z(17)
   real(kr),dimension(:),allocatable::tmp
   real(kr),parameter::qtest=99.e6_kr
   ! flag below any q value: with -1.e-9 a table ending with a negative
   ! q lost its last values (DLA, IAEA, 18 Dec 2026)
   real(kr),parameter::qflag=-1.e30_kr
   real(kr),parameter::zero=0
   integer,parameter::maxqbar=10000
   integer::mtkk,mtkchk

   !--start
   call timer(time)
   write(nsyso,&
     '(/'' heatr...prompt kerma'',48x,f8.1,''s'')') time
   write(nsyse,'(/'' heatr...'',60x,f8.1,''s'')') time

   call legnod(nqn,xqn,wqn)

   !--read user input.
   nplot=0
   read(nsysi,*) nendf,nin,nout,nplot
   call openz(nendf,0)
   call openz(nin,0)
   call openz(nout,1)
   if (nplot.ne.0) call openz(nplot,1)
   npk=0
   nqa=0
   ntemp=0
   local=0
   iprint=0
   break=0
   kkerma=0
   mtrec=0
   ! tolgr: tolerance of the common grid, 0 = the grid of the input
   ! tape as it is (DLA, IAEA, 23 Dec 2026)
   tolgr=0
   read(nsysi,*) matd,npk,nqa,ntemp,local,iprint,break,kkerma,mtrec,&
     tolgr
   if (tolgr.lt.zero.or.tolgr.gt.0.1e0_kr) call error('heatr',&
     'illegal tolgr','0 (off) or the tolerance, at most 0.1')
   ! at most 10 partial kermas (DLA, IAEA, 24 Dec 2026)
   if (npk.gt.npkusr) call error('heatr',&
     'requested too many kerma mt-s.','at most 10 partial kermas')
   ! mtrec (replaces krecoil): mt or range of mt's of MF6
   ! whose recoil subsections are removed (DLA, IAEA, Oct 2026)
   mtrec1=0
   mtrec2=0
   if (mtrec.ne.0) then
      if (abs(mtrec).lt.1000) then
         mtrec1=abs(mtrec)
         mtrec2=mtrec1
      else
         mtrec1=abs(mtrec)/1000
         mtrec2=mod(abs(mtrec),1000)
      endif
      if (mtrec1.lt.1.or.mtrec2.lt.mtrec1.or.mtrec2.gt.999)&
        call error('heatr','illegal mtrec',&
        '|mtrec|=mt or 1000*mt1+mt2 with 1<=mt1<=mt2<=999')
      if ((mtrec1.ge.18.and.mtrec2.le.21).or.&
        (mtrec1.eq.38.and.mtrec2.eq.38))&
        call mess('heatr','mtrec selects fission only',&
        'fission is never modified: no recoil removed')
   endif
   kchk=0
   if (iprint.eq.2) kchk=1
   if (iprint.eq.2) iprint=1
   ! kkerma=1 replaces mt301, 302, 304, 318, 402 by the
   ! kinematic limits, which are stored only with kchk=1 (with kchk=2,
   ! set below when mt443 is requested, hout and gheat used indices
   ! beyond the stored array: garbage values for mt302, 402)
   ! kkerma=2 floors the energy-balance kermas by the
   ! lower kinematic limit (stored with kchk=1) (DLA, IAEA, Oct 2026)
   if (kkerma.lt.0.or.kkerma.gt.3) call error('heatr',&
     'illegal kkerma','0 balance, 1 kinematic, 2 floor, 3 floor+cap')
   ! kkerma=3: group accumulators (DLA, IAEA, 2 Nov 2026)
   ! with local=1 the photon energy is deposited locally: nothing to cap
   if (kkerma.eq.3.and.local.ne.0) then
      call mess('heatr','kkerma=3 with local=1 (photons deposited',&
        'locally): no upper limit, kkerma=2 used')
      kkerma=2
   endif
   ngk=0
   if (kkerma.eq.3) ngk=18
   lgph=.false.
   ncap3=0
   rcap3=0
   cap3=0
   bal3=0
   h3d=0
   ist3=0
   ecap3=0
   dcap3=0
   ! kdiag3 previous-point values (DLA, IAEA, 5 Nov 2026)
   ep3=0
   exp3=0
   bap3=0
   hp3=0
   if (kkerma.ge.1) kchk=1
   ! the kinematic limits are also computed with kkerma=0
   ! (when the storage allows it) to warn where the energy-balance
   ! kerma is below the lower limit; lprk keeps the iprint=2 listing
   ! (DLA, IAEA, Oct 2026)
   lprk=kchk
   if (kkerma.eq.0.and.kchk.eq.0.and.3*npk+7.le.npkmax) kchk=1
   if (kkerma.eq.0.and.kchk.eq.0) call mess('heatr',&
     'too many partial kermas for the kinematic check',&
     'no check of mt301 against the kinematic limits')
   npkk=npk+3
   if (kchk.eq.1) npkk=3*npk+7+ngk
   if (npkk.gt.npkmax) call error('heatr',&
     'requested too many kerma mt-s.',&
     'at most 10 partial kermas')
   if (nqa.gt.nqamax)&
     call error('heatr','requested too many q values.',' ')
   if (npk.gt.0) then
      read(nsysi,*) (mtk(i),i=1,npk)
      ! the mt number of a partial has three digits
      ! (DLA, IAEA, 19 Dec 2026)
      do i=1,npk
         if (mtk(i).gt.999) call error('heatr',&
           'partial kerma mt above 999 cannot be written.',&
           'mt700-849: use mt403-407; mt875-891: mt316')
      enddo
   endif
   if (kkerma.eq.1) then
      if (npk.gt.0) then
         mtkk=0
         do i=1,npk
            if (mtk(i).eq.443) mtkk=i
         enddo
         if (mtkk.eq.0) then
            npk=npk+1
            if (kchk.eq.1) then
              npkk=3*npk+7+ngk
            else
              npkk=npk+3
            endif
            if (npkk.gt.npkmax) call error('heatr',&
              'requested too many kerma mt-s.',&
     'at most 10 partial kermas')
            mtk(npk)=443
         endif
       else
         npk=1
         mtk(npk)=443
       endif
   endif
   ! kkerma>=2: the rules use the partial kermas of elastic and
   ! inelastic scattering, fission and capture (lower limit of capture
   ! with the photon kicks, photons lumped in mt3, mt301 not below
   ! the sum of its parts plus the limit of the rest: kcons2, kcons3,
   ! gheat).  They acted only on the partials requested, so that mt301
   ! depended on the list: FENDL-3.2d Mo-95 and Br-79 (photons lumped
   ! in mt3) without mt402 in the list, mt301 up to 100 % lower at
   ! low energy.  The ones not requested are added here as internal
   ! partials: computed as the others, not written to the output tape
   ! (hout).  (DLA, IAEA, 25 Dec 2026)
   nhid=0
   if (kkerma.ge.2) then
      do j=1,4
         mtkk=0
         do i=1,npk
            if (mtk(i).eq.mtint(j)) mtkk=i
         enddo
         if (mtkk.eq.0) then
            npk=npk+1
            mtk(npk)=mtint(j)
            nhid=nhid+1
            mthid(nhid)=mtint(j)
         endif
      enddo
      npkk=3*npk+7+ngk
      if (npkk.gt.npkmax) call error('heatr',&
        'requested too many kerma mt-s.',&
        'at most 10 partial kermas')
   endif
   allocate(tmp(maxqbar))
   loc=1
   if (nqa.ne.0) then
      read(nsysi,*) (mta(i),i=1,nqa)
      read(nsysi,*) (qa(i),i=1,nqa)
      do i=1,nqa
         lqs(i)=0
         if (qa(i).ge.qtest) then
            lqs(i)=loc
            nz=1000
            flag=qflag
            do j=1,nz
               tmp(loc+j-1)=flag
            enddo
            read(nsysi,*) (tmp(loc+j-1),j=1,nz)
            nz0=0
            do j=1,nz
               if (tmp(loc+j-1).gt.flag) nz0=j
            enddo
            loc=loc+nz0
            if (loc.gt.maxqbar) call error('heatr',&
              'too much energy-dependent q data',' ')
         endif
      enddo
   endif
   nzq=loc-1
   if (nzq.gt.0) then
      allocate(qbar(nzq))
      do i=1,nzq
         qbar(i)=tmp(i)
      enddo
   endif
   deallocate(tmp)
   if ((nin.lt.0.and.nout.gt.0).or.(nin.gt.0.and.nout.lt.0))&
     call error('heatr',&
     'mode conversion not allowed between nin and nout.',' ')

   !--check the partial kermas
   if (npk.gt.0) then
      isave=0
      do i=1,npk
         if (mtk(i).eq.443.and.kchk.eq.0) kchk=2
         if (mtk(i).eq.301) isave=i
      enddo
      mtkchk=0
      do i=1,npk
        if (mtk(i).eq.443) then
          mtkchk=1
          exit
        endif
      enddo
      if (kkerma.eq.1.and.mtkchk.eq.0) then
        call error('heatr',' no mt=443 in input for kkerma=1!',' ')
      endif
      if (isave.gt.0) then
         call mess('heatr','mt301 always calculated',&
           '--you do not need to ask for it.')
         npk=npk-1
         if (isave.le.npk) then
            do i=isave,npk
               mtk(i)=mtk(i+1)
            enddo
         endif
      endif
      do i=1,npk
         mtp(npk+3-i)=mtk(i)
      enddo
   endif
   mtp(1)=0
   mtp(2)=301
   npk=npk+2
   ! there are always at least 2 elements in the npk array,
   ! (1)=energy, (2)=mt301 (total)
   if (npk.gt.3) call horder(mtp,npk)

   !--list all input parameters
   write(nsyso,'(/&
     &'' input endf unit ...................... '',i10/&
     &'' input pendf unit ..................... '',i10/&
     &'' output pendf unit .................... '',i10)')&
     nendf,nin,nout
   write(nsyso,'(&
     &'' mat to be processed .................. '',i10)') matd
   write(nsyso,'(&
     &'' no. temperatures (0=all) ............. '',i10/&
     &'' gamma heat (0 nonlocal, 1 local) ..... '',i10/&
     &'' print option (0 min, 1 more, 2 chk) .. '',i10)')&
     ntemp,local,iprint
   if (break.eq.zero) then
      write(nsyso,'(&
        &'' damage displacement energy ...........    default'')')
   else
      write(nsyso,'(&
        &'' damage displacement energy ........... '',f10.1,&
        &'' ev'')') break
   endif
   write(nsyso,'(&
     &'' total kerma option (kkerma) .......... '',i10/&
     &'' MF6 recoil removal (mtrec) ........... '',i10)') kkerma,mtrec
   write(nsyso,'(&
     &'' common grid tolerance (tolgr, 0 off) . '',f10.4)') tolgr
   if (ntemp.eq.0) ntemp=100
   ! the internal partials are listed apart (DLA, IAEA, 25 Dec 2026)
   j=0
   do i=3,npk
      if (lhidp(mtp(i))) cycle
      j=j+1
      if (j.eq.1) write(nsyso,'(&
        &'' partial kerma mt-s desired ........... '',i10)') mtp(i)
      if (j.gt.1) write(nsyso,'(40x,i10)') mtp(i)
   enddo
   j=0
   do i=3,npk
      if (.not.lhidp(mtp(i))) cycle
      j=j+1
      if (j.eq.1) write(nsyso,'(&
        &'' internal partials (not written) ...... '',i10)') mtp(i)
      if (j.gt.1) write(nsyso,'(40x,i10)') mtp(i)
   enddo
   if (nqa.ne.0) then
      write(nsyso,'(&
        &'' auxiliary reactions .................. '',i10)') mta(1)
      if (nqa.gt.1) write(nsyso,'(40x,i10)') (mta(i),i=2,nqa)
      write(nsyso,'(&
        &'' auxiliary q values ................... '',1p,e12.4)') qa(1)
      if (nqa.gt.1) write(nsyso,'(40x,1p,e12.4)') (qa(i),i=2,nqa)
      if (nzq.ne.0) then
         do i=1,nqa
            if (qa(i).ge.qtest) then
               nsh=0
               math=1
               mfh=1
               mth=mta(i)
               write(nsyso,'('' input q ----'')')
               call tab1io(0,nsyso,0,qbar,nb,nw)
            endif
         enddo
      endif
   endif

   !--notes on the IAEA input options, printed after the whole input
   !--listing (DLA, IAEA, 13 Oct 2026)
   write(nsyso,'(/'' notes on the input options:'')')
   select case (kkerma)
   case (0)
      write(nsyso,'(&
        &''   kkerma=0: total kerma (mt301) from the energy balance''/&
        &''   of the evaluation (as LANL); it can be negative or''/&
        &''   below the kinematic limits where the evaluation is''/&
        &''   inconsistent: warning where it is below the lower''/&
        &''   kinematic limit'')')
   case (1)
      write(nsyso,'(&
        &''   kkerma=1: mt301 is the kinematic upper limit (mt443,''/&
        &''   as the LANL kinematic kerma), not below the damage''/&
        &''   (mt444) nor the sum of the partial kermas''/&
        &''   (kkerma=1 and 2 correct the heating where the energy''/&
        &''   balance of the evaluation fails, for purr, acer and''/&
        &''   groupr).''/&
        &''   Details: mt301 and partial kermas replaced by the''/&
        &''   kinematic limits (mt301=mt443; mt302, 304, 318, 402)''/&
        &''   (upper bounds, as LANL NJOY2016.80): for fission and''/&
        &''   for mt103-107, continua and multi-particle reactions''/&
        &''   without File 6 they include the photon energy, which''/&
        &''   is counted twice if the photons are also transported''/&
        &''   (listed by k1pho; kkerma=2 keeps the energy balance);''/&
        &''   mt301 = max(mt443, mt444, sum of the disjoint partials''/&
        &''   written) at each energy: mt301 >= mt444 and''/&
        &''   mt301-mt302-mt318-mt402 >= 0 (purr) also where a''/&
        &''   reaction of the evaluation makes mt443 too low;''/&
        &''   mt443 and the partials not changed (kkerma=2 starts''/&
        &''   from the balance: max(balance, limit, sum of limits))'')')
   case default
      if (kkerma.eq.3) write(nsyso,'(&
        &''   kkerma=3: kkerma=2 (below) and mt301 not above the''/&
        &''   kinematic upper limit of each group of reactions''/&
        &''   (inelastic mt4/51-91, capture mt102, (n,xn) mt16/17/''/&
        &''   37/152/153/875-891, with or without photon data; the''/&
        &''   nonelastic reactions when the photons are lumped in''/&
        &''   mt3 and the charged-particle reactions are below 30 %''/&
        &''   of the nonelastic cross section): the photon energy''/&
        &''   missing in the evaluation is not deposited locally''/&
        &''   (an evaluation error, seen as missing photons; total''/&
        &''   energy not conserved there); fission, charged-''/&
        &''   particle reactions, mt5 and elastic as kkerma=2;''/&
        &''   mt443 and mt444 not changed.  The energy of''/&
        &''   a discrete level not given to photons (mf12 lo=2,''/&
        &''   lg=2: conversion electrons) is in the upper limit'')')
      write(nsyso,'(&
        &''   kkerma=2: mt301 is the energy balance changed as''/&
        &''   little as possible: kept where it is consistent and''/&
        &''   raised only up to the lower limit it violates (lower''/&
        &''   kinematic limits, damage mt444, sum of the partials);''/&
        &''   the upper limit (mt443) is not imposed: where photons''/&
        &''   are missing in the evaluation their energy is''/&
        &''   deposited locally (total energy conserved, local''/&
        &''   heating overestimated); for ACE and PURR''/&
        &''   (kkerma=1 and 2 correct the heating where the energy''/&
        &''   balance of the evaluation fails, for purr, acer and''/&
        &''   groupr).''/&
        &''   Details: energy balance made positive and consistent''/&
        &''   at each energy: partials not below their lower''/&
        &''   kinematic limits, mt301 not below its limit, mt301''/&
        &''   minus the partials not below the limit of the other''/&
        &''   reactions (excesses reduced by one factor where''/&
        &''   needed); the balance is kept where it is consistent;''/&
        &''   lower limit of fission: fission-product energy EFR''/&
        &''   (MT458), continued with -0.50 MeV/MeV where MT458''/&
        &''   does not give it decreasing with e (Madland 2006);''/&
        &''   lower limit of capture: e/(a+1) plus the recoil kicks''/&
        &''   of the capture photons (cascade of independent''/&
        &''   photons, mf12 mt102 or mt3 photons attributed to''/&
        &''   capture), the recoil model of the damage;''/&
        &''   lower limit of every other reaction not below its''/&
        &''   damage energy, so that mt301 >= mt444'')')
   end select
   if (mtrec.eq.0) then
      write(nsyso,'(&
        &''   mtrec=0: recoils given in MF6 used; missing recoils''/&
        &''   computed (one-particle with multi-particle correction,''/&
        &''   mt5 residual model, mt102 photon momentum)'')')
   else
      write(nsyso,'(&
        &''   mtrec: recoils (zap>2004, law/=4) removed from MF6 mt'',&
        &i4,'' to'',i4/''   (fission mt18-21, 38 excluded)'')')&
        mtrec1,mtrec2
      if (mtrec.gt.0) then
         write(nsyso,'(&
           &''   removed recoils computed with the approximations'')')
      else
         write(nsyso,'(&
           &''   removed recoils NOT computed: no recoil heating''/&
           &''   and damage for these mt (diagnostic, not physical)'')')
      endif
   endif

   !--assign scratch units
   nscr=10
   if (nendf.lt.0) nscr=-nscr
   nend4=13
   if (nendf.lt.0) nend4=-nend4
   nend6=14
   if (nendf.lt.0) nend6=-nend6
   iold=11
   inew=12
   call openz(-iold,1)
   call openz(-inew,1)
   call openz(nscr,1)
   call openz(nend4,1)
   call openz(nend6,1)

   !--process input pendf tape
   call repoz(nin)
   call repoz(nout)
   nsh=0
   call tpidio(nin,nout,0,z,nb,nw)
   call findf(matd,1,451,nin)
   itemp=0

   !--loop over desired temperatures for this mat
   idone=0
   do while (idone.eq.0)
      call contio(nin,0,0,z,nb,nw)
      if (math.ne.matd) then
         idone=1
      else
         itemp=itemp+1
         if (itemp.gt.ntemp) then
            idone=1
         else
            za=c1h
            awr=c2h
            emc2=amassn*amu*clight*clight/ev
            tm=emc2*(awr+1)
            rtm=1/tm

            !--check on default damage displacement energy
            if (break.eq.zero) then
               iz=nint(za/1000)
               if (iz.eq.4) then
                  break=31
               else if (iz.eq.6) then
                  break=31
               else if (iz.eq.12) then
                  break=25
               else if (iz.eq.13) then
                  break=27
               else if (iz.eq.14) then
                  break=25
               else if (iz.eq.20) then
                  break=40
               else if (iz.ge.22.and.iz.le.29) then
                  break=40
               else if (iz.eq.40) then
                  break=40
               else if (iz.eq.41) then
                  break=40
               else if (iz.eq.42) then
                  break=60
               else if (iz.eq.47) then
                  break=60
               else if (iz.eq.73) then
                  break=90
               else if (iz.eq.74) then
                  break=90
               else if (iz.eq.79) then
                  break=30
               else if (iz.eq.82) then
                  break=25
               else
                  break=25
               endif
               write(nsyso,'(/'' default damage energy ='',f5.1,&
                 &'' ev'')') break
            endif

            !--analyze dictionary and read energy grids.
            ! (DLA, IAEA, 18 Dec 2026)
            lk9=(local.eq.0.and.kkerma.ne.1)
            call hinit(iold,nend4,nend6,nscr)
            ! reactions without photon data (diagnostic)
            ! (DLA, IAEA, 18 Oct 2026)
            if (itemp.eq.1) call phless
            ! kkerma=1, reactions whose kinematic limit
            ! includes their photon energy (DLA, IAEA, 18 Oct 2026)
            if (itemp.eq.1.and.kkerma.eq.1) call k1pho

            !--calculate heating from neutron files.
            call timer(time)
            write(nsyso,'(&
              &61x,''temp'',i2,2x,f8.1,''s'')') itemp,time
            call nheat(iold,inew,nscr,nend4,nend6,local)

            !--correct for gamma production.
            if (mgam.gt.0.and.mgam.ne.10.and.local.eq.0) then
               call timer(time)
               write(nsyso,'(&
                 &61x,''temp'',i2,2x,f8.1,''s'')') itemp,time
               call gheat(iold,inew,nscr)
            endif

            !--write kermas on pendf tape.
            ! tolgr>0: the tape of this temperature goes to a scratch
            ! unit and hgrid copies it with all its MF3 sections on
            ! the common grid (DLA, IAEA, 23 Dec 2026)
            if (tolgr.gt.zero) then
               call hsel(iold,inew)
               ! the nodes of the model are computed (DLA, IAEA, 23 Dec 2026)
               call hpas2(iold,inew,nscr,nend4,nend6,local)
               ! if no node was added the grid of the tape is the
               ! common grid already: the tape is written directly
               ! (DLA, IAEA, 25 Dec 2026)
               nadd=0
               do i=1,ngt
                  if (kgr(i).gt.0) nadd=nadd+1
               enddo
               if (nadd.gt.0) then
                  noutr=nout
                  nout=17
                  if (noutr.lt.0) nout=-nout
                  call openz(nout,1)
                  call repoz(nout)
                  call hout(iold)
                  nsg=nout
                  nout=noutr
                  call hgrid(nsg,nout,itemp)
                  call closz(nsg)
               else
                  call hout(iold)
                  write(nsyso,'(/&
                    &'' common grid: nodes added to the tape . '',i10)')&
                    nadd
               endif
            else
               call hout(iold)
            endif
         endif
      endif
   enddo

   !--heatr is finished.
   if (allocated(egr)) deallocate(egr)
   if (allocated(egt)) deallocate(egt)
   if (allocated(etp)) deallocate(etp)
   ntp=0
   if (allocated(qmod)) deallocate(qmod)
   if (allocated(tqv)) deallocate(tqv)
   if (allocated(qtq)) deallocate(qtq)
   if (allocated(ecn)) deallocate(ecn)
   if (allocated(edk)) deallocate(edk)
   if (allocated(kgr)) deallocate(kgr)
   if (allocated(e5t)) deallocate(e5t,d5t,h5t)
   if (allocated(c458)) deallocate(c458)
   if (allocated(cpoly)) deallocate(cpoly)
   if (allocated(hpoly)) deallocate(hpoly)
   if (allocated(afr)) deallocate(afr)
   if (allocated(anp)) deallocate(anp)
   if (allocated(agp)) deallocate(agp)
   call atend(nout,0)
   call repoz(nout)
   call repoz(nin)
   call repoz(nendf)
   call closz(nin)
   call closz(nout)
   call closz(nendf)
   call closz(-iold)
   call closz(-inew)
   call closz(nscr)
   call closz(nend4)
   call closz(nend6)
   call timer(time)
   write(nsyso,'(/69x,f8.1,''s''/&
     &1x,7(''**********''),''*******'')') time
   return
   end subroutine heatr

   subroutine horder(iarray,n)
   !-------------------------------------------------------------------
   ! Arrange the n elements of iarray in ascending order.
   !-------------------------------------------------------------------
   ! externals
   integer::n,iarray(n)
   ! internals
   integer::i,j,isave

   do i=1,n
      do j=i,n
         if (iarray(i).gt.iarray(j)) then
            isave=iarray(i)
            iarray(i)=iarray(j)
            iarray(j)=isave
         endif
      enddo
   enddo
   return
   end subroutine horder

   subroutine hinit(iold,nend4,nend6,nscr)
   !-------------------------------------------------------------------
   ! Analyze dictionary and set necessary flags.
   ! Read energy grid of total cross section.
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides repoz,error,mess,loada
   use endf   ! provides endf routines and variables
   ! externals
   integer::iold,nend4,nend6,nscr
   ! internals
   integer::ifiss,i519,nb,nw,n6,nx,i,ifini,ii6,lf,n,nk,nfc,ifc
   integer::mfd,mtd,j,idone,mf4,mt4,ie,nmu,imu,npkk,idis
   integer::ielem,ik,nr,idnx,nen,law
   integer::lrel,nmod,nlib6
   integer::i6t,nl,l
   integer::lct6,iph102,nrec102,n4rec102,npho102,ipm102,lep6,nbad6
   integer::ie1bad,iok,nwl
   logical::chk102
   real(kr)::q102,ekick,ekmax,emx102,elim102
   real(kr)::e1bad,ek1bad,em1bad,ex1bad,el1bad
   real(kr),dimension(:),allocatable::rb
   character(60)::strng2
   integer::nscr6,l0,nb0,nw0
   ! yields where the cross section is zero (DLA, IAEA, 23 Dec 2026)
   integer::nyz,nyz6,mat6s,mf6s,mt6s
   real(kr)::yzm
   logical::lx3
   real(kr),dimension(:),allocatable::a3x
   integer::nrm,nrmt,imiss
   ! residual of File 6 given without distribution (DLA, IAEA, 19 Dec 2026)
   integer::ilp6,nhv0,nhvd,izhv0
   logical::inrec,norec
   integer::nk6(maxmf6)
   real(kr)::zar,awrr,e,enext,y,yld,test,efix
   real(kr)::c(ncrec)
   character(60)::strng
   real(kr),dimension(:),allocatable::scr,dic
   ! File 6 yield buffer: 5248 words needed in NDLIB (JENDL-5 MT201-207
   ! preprocessed) (DLA, IAEA, 5 Nov 2026)
   integer,parameter::nwscr6=15000
   real(kr),dimension(:),allocatable::bufo
   real(kr),parameter::fact=.99999e0_kr
   real(kr),parameter::rup=1.000000001e0_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::zero=0
   real(kr),parameter::mevev=1.e-6_kr
   real(kr),parameter::tol=1.e-5_kr

   !--analyze dictionary
   n3d=0
   ngd=0
   lrel=0
   nmod=0
   i6=0
   mt103=0
   mt104=0
   mt105=0
   mt106=0
   mt107=0
   mt16=0
   nmiss4=0
   ibkm=0
   mgam=0
   ifiss=0
   mt19=0
   i519=0
   n5mt=0
   n4mt=0
   mt458=0
   efrs=1.e30_kr
   efrst=0
   qdel=0
   jp=0
   jpn=0
   jpp=0
   etop=20000000
   ebot=1
   ebot=ebot/100000
   etabmax=-1.0
   call repoz(nendf)
   call tpidio(nendf,0,0,c(1),nb,nw)
   call findf(matd,1,451,nendf)
   call contio(nendf,0,0,c(1),nb,nw)
   n6=n2h
   nlib6=n1h
   lpsh6=.true.
   npm6=0
   call contio(nendf,0,0,c(1),nb,nw)
   nx=0
   if (n1h.ne.0) then
      iverf=4
      nx=n6
   else if (n2h.eq.0) then
      iverf=5
   else
      iverf=6
   endif
   call skiprz(nendf,-1)
   if (iverf.ge.5) call contio(nendf,0,0,c(1),nb,nw)
   if (iverf.eq.6) call contio(nendf,0,0,c(1),nb,nw)
   if (iverf.eq.6) then
      if (c2h.gt.etop) etop=c2h
      lrel=l1h
      nmod=n2h
      ! convention of the primary photons of File 6, as acer (acelpp):
      ! ENDF/B-VIII.1 (nlib=0, nver=8, lrel=1) gives the photon energy
      ! at each incident energy (DLA, IAEA, 18 Dec 2026)
      if (nlib6.eq.0.and.nmod.eq.8.and.lrel.eq.1) lpsh6=.false.
   endif
   allocate(scr(npage+50))
   call hdatio(nendf,0,0,scr,nb,nw)
   do while (nb.ne.0)
      call moreio(nendf,0,0,scr,nb,nw)
   enddo
   if (iverf.ge.5) nx=n2h
   deallocate(scr)
   ! the sections are read on the tape: the directory of mf1 is not
   ! reliable (DLA, IAEA, 31 Dec 2026)
   call secdic(nendf,matd,nx,15,dic,nw)
   allocate(scr(max(nw,npage+50)))
   scr(1:nw)=dic(1:nw)
   deallocate(dic)
   if (nw.ne.0) then
      i=1
      ifini=0
      do while (i.le.nw.and.ifini.eq.0)
         mfd=nint(scr(i+2))
         mtd=nint(scr(i+3))
         if (mfd.ne.2) then
            if (mfd.eq.12.and.mtd.ne.460) mgam=1
            if (mfd.eq.13) mgam=1
            if (mfd.ge.13) then
               ifini=1
            else
               if (mfd.le.3) then
                  if (mfd.eq.1.and.mtd.eq.458) mt458=1
                  if (mtd.eq.19) mt19=1
                  if (mtd.eq.18.or.mtd.eq.19) ifiss=1
                  if (iverf.ge.6) then
                     if (mtd.ge.600.and.mtd.lt.650) mt103=1
                     if (mtd.ge.650.and.mtd.lt.700) mt104=1
                     if (mtd.ge.700.and.mtd.lt.750) mt105=1
                     if (mtd.ge.750.and.mtd.lt.800) mt106=1
                     if (mtd.ge.800.and.mtd.lt.850) mt107=1
                     ! mt891 (continuum) included (was .lt.891)
                     ! (DLA, IAEA, Oct 2026)
                     if (mtd.ge.875.and.mtd.le.891) mt16=1
                     if (mtd.ge.600.and.mtd.le.850) then
                        j=i
                        idone=0
                        do while (j.le.nw.and.idone.eq.0)
                           mf4=nint(scr(j+2))
                           mt4=nint(scr(j+3))
                           if (mf4.eq.4.and.mt4.eq.mtd) then
                              idone=1
                           else
                              if (mf4.eq.6.and.mt4.eq.mtd) then
                                 idone=1
                              else
                                 j=j+6
                              endif
                           endif
                        enddo
                        if (idone.eq.0) then
                           write(strng,'(&
                             &''mf4 and 6 missing, '',&
                             &''isotropy assumed for mt '',i3)') mtd
                           call mess('hinit',strng,' ')
                           ! (DLA, IAEA, 31 Dec 2026) not checked before
                           if (nmiss4.ge.size(miss4)) call error('hinit',&
                             'too many reactions without mf4 or mf6',' ')
                           nmiss4=nmiss4+1
                           miss4(nmiss4)=mtd
                        endif
                     endif
                  else
                     if (mtd.ge.700.and.mtd.lt.720) mt103=1
                     if (mtd.ge.720.and.mtd.lt.740) mt104=1
                     if (mtd.ge.740.and.mtd.lt.760) mt105=1
                     if (mtd.ge.760.and.mtd.lt.780) mt106=1
                     if (mtd.ge.780.and.mtd.lt.800) mt107=1
                     if (mtd.ge.700.and.mtd.le.800) then
                        j=i
                        idone=0
                        do while (j.le.nw.and.idone.eq.0)
                           mf4=nint(scr(j+2))
                           mt4=nint(scr(j+3))
                           if (mf4.eq.4.and.mt4.eq.mtd) then
                              idone=1
                           else
                              if (mf4.eq.6.and.mt4.eq.mtd) then
                                 idone=1
                              else
                                 j=j+6
                              endif
                           endif
                        enddo
                        if (idone.eq.0) then
                           write(strng,'(&
                             &''mf4 and 6 missing, '',&
                             &''isotropy assumed for mt '',i3)') mtd
                           call mess('hinit',strng,' ')
                           ! (DLA, IAEA, 31 Dec 2026) not checked before
                           if (nmiss4.ge.size(miss4)) call error('hinit',&
                             'too many reactions without mf4 or mf6',' ')
                           nmiss4=nmiss4+1
                           miss4(nmiss4)=mtd
                        endif
                     endif
                  endif
               else
                  if (mfd.eq.5) then
                     if (mtd.eq.19) i519=1
                     ! more than maxmf5 were left out without a message
                     ! (the same in mf4) (DLA, IAEA, 31 Dec 2026)
                     if (n5mt.ge.maxmf5) call error('hinit',&
                       'too many mf5 reactions','increase maxmf5')
                     n5mt=n5mt+1
                     mt5l(n5mt)=mtd
                  else if (mfd.eq.4) then
                     if (n4mt.ge.maxmf5) call error('hinit',&
                       'too many mf4 reactions','increase maxmf5')
                     n4mt=n4mt+1
                     mt4l(n4mt)=mtd
                  else if (mfd.eq.6) then
                     i6=i6+1
                     if (i6.gt.maxmf6) call error('hinit',&
                       'too many mf6 reactions',' ')
                     mt6(i6)=mtd
                  endif
               endif
            endif
         endif
         i=i+6
      enddo
      ! lists of the File 3 and File 12/13 sections for the
      ! diagnostic of reactions without photon data (phless)
      ! (DLA, IAEA, 18 Oct 2026)
      do j=1,nw,6
         mfd=nint(scr(j+2))
         mtd=nint(scr(j+3))
         if (mfd.eq.3.and.n3d.lt.maxphl) then
            n3d=n3d+1
            mt3d(n3d)=mtd
         else if ((mfd.eq.12.or.mfd.eq.13).and.mtd.ne.460.and.&
           ngd.lt.maxphl) then
            ngd=ngd+1
            mtgd(ngd)=mtd
         endif
      enddo
   endif
   if (mt19.eq.1.and.i519.eq.0) mt19=2
   if (mt19.eq.1) call mess('hinit','mt18 is redundant',&
     '19, 20, 21, ... will be used.')
   if (mt19.eq.2) call mess('hinit','mt19 has no spectrum',&
     'mt18 spectrum will be used.')

   !--calculate q change for fissionables in mt 458
   if (ifiss.ne.0) then
      if (allocated(scr)) deallocate(scr)
      nw=10000
      allocate(scr(nw))
      if (allocated(c458)) deallocate(c458)
      if (allocated(cpoly)) deallocate(cpoly)
      if (allocated(hpoly)) deallocate(hpoly)
      if (allocated(afr)) deallocate(afr)
      if (allocated(anp)) deallocate(anp)
      if (allocated(agp)) deallocate(agp)
      if (mt458.eq.1) then
         call findf(matd,1,458,nendf)
         call contio(nendf,0,0,scr,nb,nw)
         lfc=nint(scr(4))
         nfc=nint(scr(6))
         ifc1=0
         ifc2=0
         ifc3=0
         ifc4=0
         ifc5=0
         ifc6=0
         l=1
         call listio(nendf,0,0,scr(l),nb,nw)
         l=l+nw
         do while (nb.ne.0)
            call moreio(nendf,0,0,scr(l),nb,nw)
            l=l+nw
         enddo
         nply=nint(scr(4))
         if (lfc.eq.0) then
            allocate(cpoly(0:nply))
            allocate(hpoly(0:nply))
            cpoly=0
            hpoly=0
         endif
         allocate(c458(nint(scr(5))))
         ! save polynomial coefficients ... c0 & c1 terms are ok,
         ! but for endf/b-vii.1, c2 and higher are mistakenly given
         ! as if the energy will be given in MeV and therefore need
         ! correction.
         write(nsyso,'(/,&
           &'' fission energy components''/)')
         c458(1:18)=scr(7:24)    ! scr is a list record
         if (lfc.eq.0) then      ! thermal point or polynomial
            qdel=c458(5)+c458(9)+c458(11) ! delayed fission Q at 0 eV
            if (nply.ge.1) then
               c458(19:36)=scr(25:42)
               if (nply.gt.1) then
                  do n=2,nply
                     if (nmod.ne.7.or.lrel.ne.1) then ! endf/b-vii.1 correction
                        efix=1
                     else
                        efix=mevev**(n-1)
                     endif
                     c458(1+18*n:18+18*n)=scr(7+18*n:24+18*n)*efix
                  enddo
               endif
               write(nsyso,'(&
                 &''   fission products: polynomial of order '',i2/&
                 &''   prompt neutrons : polynomial of order '',i2/&
                 &''   prompt gammas   : polynomial of order '',i2)')&
                 nply,nply,nply
            else
               write(nsyso,'(&
                 &''   fission products: thermal point''/&
                 &''   prompt neutrons : thermal point''/&
                 &''   prompt gammas   : thermal point'')')
            endif
            do  i=0,nply
               cpoly(i)=c458(1+i*18)+c458(3+i*18)+c458(7+i*18)
               hpoly(i)=c458(1+i*18)+c458(7+i*18)
            enddo
         else if (lfc.eq.1) then ! tabulated components
            qdel=0
            do i=1,nfc
               l=1
               call tab1io(nendf,0,0,scr(l),nb,nw)
               do while (nb.ne.0)
                  l=l+nw
                  call moreio(nendf,0,0,scr(l),nb,nw)
               enddo
               ifc=l2h
               nl=6+2*n1h+2*n2h
               if (etabmax.lt.0) then
                  etabmax=scr(nl-1)
               else
                  if ((abs(etabmax-scr(nl-1))/etabmax).gt.tol) then
                     write(strng,'(''upper energy mismatch for ifc='',i2,&
                        &'' in mt=458.'')')ifc
                     call error('hinit',strng,' ')
                  endif
               endif
               if (ifc.eq.1) then      ! EFR is tabulated
                  ifc1=1
                  allocate(afr(1:nl))
                  afr(1:nl)=scr(1:nl)
               else if (ifc.eq.2) then ! ENP is tabulated
                  ifc2=1
                  allocate(anp(1:nl))
                  anp(1:nl)=scr(1:nl)
               else if (ifc.eq.3) then ! END is tabulated
                  ifc3=1
                  qdel=qdel+scr(6+2*n1h+2)
               else if (ifc.eq.4) then ! EGP is tabulated
                  ifc4=1
                  allocate(agp(1:nl))
                  agp(1:nl)=scr(1:nl)
               else if (ifc.eq.5) then ! EGD is tabulated
                  ifc5=1
                  qdel=qdel+scr(6+2*n1h+2)
               else if (ifc.eq.6) then ! EB is tabulated
                  ifc6=1
                  qdel=qdel+scr(6+2*n1h+2)
               endif
            enddo
            if (ifc3.eq.0) qdel=qdel+c458(5)
            if (ifc5.eq.0) qdel=qdel+c458(9)
            if (ifc6.eq.0) qdel=qdel+c458(11)
            if (ifc1.eq.1) then
               write(nsyso,'(''   fission products: tabulated values'')')
            else
               write(nsyso,'(''   fission products: thermal point'')')
            endif
            if (ifc2.eq.1) then
               write(nsyso,'(''   prompt neutrons : tabulated values'')')
            else
               write(nsyso,'(''   prompt neutrons : thermal point'')')
            endif
            if (ifc4.eq.1) then
               write(nsyso,'(''   prompt gammas   : tabulated values'')')
            else
               write(nsyso,'(''   prompt gammas   : thermal point'')')
            endif
            if (etabmax.lt.0) then
               write(strng,'(''no tabulated fission q components found'',&
                  &'' in mt=458.'')')
               call error('nheat',strng,' ')
            endif
         else
            call error('hinit','bad LFC in mt=458.',' ')
         endif
         ! fission lower limit: e* above which EFR is not decreasing
         ! (DLA, IAEA, 16 Oct 2026)
         call efrcut(etop)
      else
         lfc=0
         nply=0
         allocate(cpoly(0:nply))
         cpoly=0
         ! fission heating from the MF3 q (delayed energy included),
         ! without lower limit (DLA, IAEA, 16 Oct 2026)
         call mess('hinit','mt458 is missing for this mat',&
           'fission heat from mf3 q (delayed incl.), no lower limit')
      endif
   endif
   !
   !-- Explore mf6 for implementing the mtrec option (replaces
   !-- krecoil) (DLA, IAEA, Oct 2026):
   !--
   !-- mtrec = 0 : keep recoil data
   !-- mtrec1 <= mt <= mtrec2 : remove the recoil subsections
   !--   (zap > 2004 and law /= 4) of mt; fission (mt=18, 19-21, 38)
   !--   is never modified, but if mt=18 and jp>0, then mt=18 data
   !--   is removed from mf6.
   !--   the temporary tape nscr6 is created from the endf tape.
   ! (DLA, IAEA, Oct 2026)
   nscr6=16
   nrmt=0
   if (nendf.lt.0) nscr6=-nscr6
   call openz(nscr6,1)
   call repoz(nscr6)
   nsp=1
   math=1
   call afend(nscr6,0)
   if (i6.gt.0) then
     do ii6=1,i6
       nk6(ii6)=0
     enddo
     ii6=0
     call findf(matd,6,0,nendf)
     mfh=6
     do while (mfh.eq.6)
       call contio(nendf,0,0,scr,nb0,nw0)
       if (mfh.ne.0.and.mth.ne.0) then
         nk=n1h
         if (mth.eq.18) then
           jp=l1h
           jpn=mod(jp,10)
           jpp=jp-10*jpn   ! was jp-10*jp (jpp is not used)
           ! (DLA, IAEA, Oct 2026)
         endif
         inrec=(mtrec.ne.0.and.mth.ge.mtrec1.and.mth.le.mtrec2.and.&
           .not.((mth.ge.18.and.mth.le.21).or.mth.eq.38))
         if (.not.inrec) then
           if (mth.eq.18.and.jp.ne.0) then
             !--delete mt=18 from mt6 array and skip this section (DLA, IAEA)
             i6t=i6
             do i=1,i6t
               if (mt6(i).lt.18) cycle
               if (mt6(i).eq.18) i6=i6-1
               if (mt6(i).gt.18 .and. i6.ne.i6t) mt6(i-1)=mt6(i)
             enddo
             call tosend(nendf,0,0,scr)
           else
             ii6=ii6+1
             nk6(ii6)=nk
             nsh=1
             call contio(0,nscr6,0,scr,nb0,nw0)
             call tosend(nendf,nscr6,0,scr)
           endif
         else
           l0=1+nw0
           idone=0
           nrm=0
           do ik=1,nk
             l=l0
             call tab1io(nendf,0,0,scr(l),nb,nw)
             zap=c1h
             law=l2h
             if ((zap.ge.0.and.zap.le.2004.0).or.law.eq.4) then
               if (idone.eq.0) then
                 ii6=ii6+1
                 nsh=1
                 call contio(0,nscr6,0,scr(1),nb0,nw0)
                 idone=1
               endif
               nk6(ii6)=nk6(ii6)+1
               call tab1io(0,nscr6,0,scr(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  call moreio(nendf,nscr6,0,scr(l),nb,nw)
                  l=l+nw
               enddo
               call skip6(nendf,nscr6,0,scr(l0),law)
             else
               nrm=nrm+1
               l=l+nw
               do while (nb.ne.0)
                  call moreio(nendf,0,0,scr(l),nb,nw)
                  l=l+nw
               enddo
               call skip6(nendf,0,0,scr(l0),law)
             endif
           enddo
           if (nrm.gt.0) then
             nrmt=nrmt+1
             write(nsyso,'(''   mtrec: mf6 mt'',i4,'':'',i4,'' of'',i4,&
               &'' subsections removed (recoils)'')') mth,nrm,nk
           else
             write(nsyso,'(''   mtrec: mf6 mt'',i4,&
               &'' has no recoil subsection to remove'')') mth
           endif
           if (idone.gt.0) then
             call asend(nscr6,0)
           else
             !--delete mt=mth from mt6 array (DLA, IAEA)
             write(strng,'(a,i3,a,i7)')'no data in mf6, mt',mth,&
               ' after mtrec=',mtrec
             call mess('hinit',strng,'reaction removed from mf6')
             i6t=i6
             do i=1,i6t
               if (mt6(i).lt.mth) cycle
               if (mt6(i).eq.mth) i6=i6-1
               if (mt6(i).gt.mth .and. i6.ne.i6t) mt6(i-1)=mt6(i)
             enddo
           endif
         endif
       endif
     enddo
     if (i6.ne.ii6) then ! checking
       write(strng,'(a,i3,a,i3,a,i7)')' i6 != ii6 -> ',i6,' != ',ii6,&
         ' after mtrec=',mtrec
       call mess('hinit',strng,'i6 set equal to ii6')
       i6=ii6
     endif
     if (mtrec.ne.0) then
       write(strng,'(''mtrec='',i7,'': recoils removed in'',i4,&
         &'' reactions'')') mtrec,nrmt
       if (mtrec.gt.0) then
         call mess('hinit',strng,'removed recoils computed (approx.)')
       else
         call mess('hinit',strng,'removed recoils not computed')
       endif
     endif
   endif
   call afend(nscr6,0)
   call amend(nscr6,0)
   call atend(nscr6,0)
   call repoz(nscr6)

   !--prepare a scratch tape for file 6
   !--check for missing recoil subsections
   !--and check for photon data
   ! the File 6 records (TAB1 of the yields with moreio) are read
   ! whole into scr: scr sized for long yield tables (LANL: scr of
   ! the dictionary size, overflow with more than ~300 points)
   ! (DLA, IAEA, 4 Nov 2026)
   if (size(scr).lt.nwscr6) then
      deallocate(scr)
      allocate(scr(nwscr6))
      scr=0 ! (DLA, IAEA, 5 Nov 2026)
   endif
   i6p=0
   mt6yp=0
   if (i6.gt.0) then
      call repoz(nend6)
      nsp=1
      math=1
      call afend(nend6,0)
      ! q value of mt102 (File 3) for the kinematic
      ! check of File 6 capture recoil distributions (DLA, IAEA, 5 Oct 2026)
      q102=0
      do i=1,i6
         if (mt6(i).eq.102) then
            call findf(matd,3,102,nendf)
            call contio(nendf,0,0,scr,nb,nw)
            call tab1io(nendf,0,0,scr,nb,nw)
            q102=c2h
         endif
      enddo
      call findf(matd,6,0,nscr6)
      ii6=0
   endif
   mfh=6
   do while (mfh.eq.6)
      call contio(nscr6,0,0,scr,nb,nw)
      if (mfh.ne.0) then
         if (mth.ne.0) then
            ii6=ii6+1
            nk=nk6(ii6)
            n1h=nk
            scr(5)=nk
            call contio(0,nend6,0,scr,nb,nw)
            mt6no(ii6)=0
            mt6bad(ii6)=0
            ! mtrec<0, no recoil computed for these mt
            ! (DLA, IAEA, Oct 2026)
            norec=(mtrec.lt.0.and.mth.ge.mtrec1.and.mth.le.mtrec2.and.&
              .not.((mth.ge.18.and.mth.le.21).or.mth.eq.38))
            imiss=0
            ilp6=0
            nhv0=0
            nhvd=0
            izhv0=0
            lct6=nint(scr(4))
            iph102=0
            nrec102=0
            n4rec102=0
            npho102=0
            ipm102=0
            zar=c1h+1
            awrr=c2h+1
            ielem=mod(nint(c1h),1000)
            ! cross section of this reaction in the evaluation, for the
            ! check of its yields (DLA, IAEA, 23 Dec 2026)
            mat6s=math
            mf6s=mfh
            mt6s=mth
            call lod3(nendf,mt6s,a3x,lx3)
            math=mat6s
            mfh=mf6s
            mth=mt6s
            nyz6=0
            yzm=0
            do ik=1,nk
               l=1
               call tab1io(nscr6,0,0,scr(l),nb,nw)
               l=l+nw
               ! the whole yield TAB1 must fit in scr (DLA, IAEA, 5 Nov 2026)
               if (6+2*nint(scr(5))+2*nint(scr(6)).gt.size(scr)) then
                  write(strng,'(''mf6 mt'',i3,'' yield'',i7,'' words >'',&
                    &i7)') mth,6+2*nint(scr(5))+2*nint(scr(6)),size(scr)
                  call error('hinit',strng,'increase nwscr6')
               endif
               do while (nb.ne.0)
                  call moreio(nscr6,0,0,scr(l),nb,nw)
                  l=l+nw
               enddo
               ! a yield above the number of nucleons given at an energy
               ! where the cross section of the reaction is zero (a
               ! production divided by zero in the evaluation; FENDL-3.2d
               ! Cr-52 mt5: 5.5e8 and 1.1e9 at 11.5 and 12 MeV) is zero
               ! times a number at that energy, but between it and the
               ! next energy with cross section the yield interpolated by
               ! its law gave hundreds of barns of production: it takes
               ! the yield of the nearest energy of its table where the
               ! cross section is not zero.  (DLA, IAEA, 23 Dec 2026)
               if (lx3) then
                  call yzfix(scr,a3x,awr+1,nyz,yzm)
                  nyz6=nyz6+nyz
               endif
               l=1
               call tab1io(0,nend6,0,scr(l),nb,nw)
               do while (nb.ne.0)
                  l=l+nw
                  call moreio(0,nend6,0,scr(l),nb,nw)
               enddo
               nr=n1h
               zap=c1h
               law=l2h
               ! last light particle with a distribution; heavy products
               ! with and without distribution (DLA, IAEA, 19 Dec 2026)
               if (nint(zap).gt.0.and.nint(zap).le.2004.and.law.ne.0) ilp6=ik
               if (nint(zap).gt.2004) then
                  if (law.eq.0) then
                     nhv0=nhv0+1
                     izhv0=nint(zap)
                  else
                     nhvd=nhvd+1
                  endif
               endif
               if (nint(zap).eq.0) then
                  i6p=i6p+1
                  mt6yp(i6p)=mth
               endif
               lf=l1h
               if (mth.eq.5) zar=0
               if (mth.ne.5) then
                  yld=scr(6+2*nr+2)
                  zar=zar-zap*yld
                  awrr=awrr-c2h*yld
                  if (zap.eq.zero.and.(ik.gt.1.or.nk.eq.1)) then
                     if (nk.ne.1.or.zap.ne.zero) then
                        if (zar.ne.zero) then
                           test=3000
                           if (ielem.ne.0.or.abs(zar).ge.test) then
                              write(strng,'(''mf6, mt'',i3,&
                                &'' does not give recoil za='',i6)')&
                                mth,nint(zar)
                              if (norec) then
                                 imiss=nint(zar)
                              else if (mth.eq.102) then
                                 call mess('hinit',strng,&
                                   'photon momentum recoil used.')
                              else if (mth.ne.10) then
                                 call mess('hinit',strng,&
                                   'one-particle recoil approx. used.')
                              endif
                              if (mth.ne.102.and..not.norec)&
                                mt6no(ii6)=ik-1
                              if (mth.eq.102.and..not.norec) ipm102=1
                              zar=0
                           endif
                        endif
                     endif
                  endif
               endif
               ! the test for a recoil without distribution
               ! used lf (LIP) instead of LAW (DLA, IAEA, 5 Oct 2026)
               if (mth.eq.102) then
                  if (zap.eq.zero) then
                     npho102=npho102+1
                     if (iph102.eq.0) iph102=ik
                  else
                     nrec102=nrec102+1
                     if (law.eq.4) n4rec102=n4rec102+1
                     if (npho102.gt.0.and.law.ne.4) then
                        write(strng,'(''mf6, mt'',i3,&
                          &'' recoil subsection after photons'')') mth
                        call mess('hinit',strng,&
                          'ENDF-6 order violated: correct evaluation')
                     endif
                     if (law.eq.0) then
                        write(strng,'(''mf6, mt'',i3,&
                         &'' has recoil with no spectrum'')') mth
                        call mess('hinit',strng,&
                                        'photon momentum recoil used.')
                        ipm102=1
                     endif
                  endif
               endif
               if (zap.eq.zero) mgam=10+mod(mgam,10)
               if (law.eq.6) then
                  call contio(nscr6,nend6,0,scr,nb,nw)
               else if (law.eq.1.or.law.eq.2.or.law.eq.5) then
                  call tab2io(nscr6,nend6,0,scr,nb,nw)
                  ne=n2h
                  lep6=l2h
                  chk102=(mth.eq.102.and.zap.gt.zero.and.law.eq.1)
                  nbad6=0
                  do ie=1,ne
                     call listio(nscr6,nend6,0,scr,nb,nw)
                     if (chk102) then
                        ! kinematic check of the recoil
                        ! (DLA, IAEA, 5 Oct 2026)
                        nwl=nint(scr(5))+6
                        if (allocated(rb)) deallocate(rb)
                        allocate(rb(nwl+npage+50))
                        rb(1:nw)=scr(1:nw)
                        l=1+nw
                        do while (nb.ne.0)
                           call moreio(nscr6,nend6,0,rb(l),nb,nw)
                           l=l+nw
                        enddo
                        call rec102(rb,lep6,q102,zap,lct6,iok,&
                          ekick,ekmax,emx102,elim102)
                        if (iok.eq.0) then
                           if (nbad6.eq.0) then
                              ie1bad=ie
                              e1bad=rb(2)
                              ek1bad=ekick
                              em1bad=ekmax
                              ex1bad=emx102
                              el1bad=elim102
                           endif
                           nbad6=nbad6+1
                        endif
                     else
                        do while (nb.ne.0)
                           call moreio(nscr6,nend6,0,scr,nb,nw)
                        enddo
                     endif
                  enddo
                  if (chk102.and.nbad6.gt.0) then
                     write(strng,'(''mf6 mt'',i3,'' recoil za'',i6,&
                       &'' fails kinematic check'')') mth,nint(zap)
                     write(strng2,'(''at'',i4,'' of'',i4,&
                       &'' energies: photon momentum recoil'')')&
                       nbad6,ne
                     call mess('hinit',strng,strng2)
                     write(nsyso,'(&
                       &''   first failure at e='',1p,e11.4,'' ev:''/&
                       &''   mean kick='',e11.4,'' ev, allowed '',&
                       &e11.4,'' to '',e11.4,'' ev''/&
                       &''   max secondary energy='',e11.4,&
                       &'' ev, allowed '',e11.4,'' ev'')')&
                       e1bad,ek1bad,em1bad/20,1.1e0_kr*em1bad,&
                       ex1bad,el1bad
                     mt6bad(ii6)=ik
                     ipm102=1
                  endif
               else if (law.eq.7) then
                  call tab2io(nscr6,nend6,0,scr,nb,nw)
                  ne=n2h
                  do ie=1,ne
                     call tab2io(nscr6,nend6,0,scr,nb,nw)
                     nmu=n2h
                     do imu=1,nmu
                        call tab1io(nscr6,nend6,0,scr,nb,nw)
                        do while (nb.ne.0)
                           call moreio(nscr6,nend6,0,scr,nb,nw)
                        enddo
                     enddo
                  enddo
               else if (law.lt.0) then
                  call skip6(nscr6,nend6,0,scr,law)
               endif
            enddo
            if (zar.ne.zero) then
               test=3000
               if (ielem.ne.0.or.abs(zar).ge.test) then
                  write(strng,'(''mf6, mt'',i3,&
                    &'' does not give recoil za='',i6)') mth,nint(zar)
                  if (norec) then
                     imiss=nint(zar)
                  else if (mth.eq.102) then
                     call mess('hinit',strng,&
                       'photon momentum recoil used.')
                  else if (mth.ne.10) then
                     call mess('hinit',strng,&
                       'one-particle recoil approx. used.')
                  endif
                  if (mth.ne.102.and..not.norec) mt6no(ii6)=nk
                  if (mth.eq.102.and..not.norec) ipm102=1
               endif
            endif
            ! residual given only without distribution (law 0) in a
            ! section other than mt5 (mt5tab), capture (photon momentum)
            ! and fission: sixbar skips it and, the charge of the section
            ! being balanced, no recoil was generated: no recoil in the
            ! upper kinematic limit and no recoil damage (same in the
            ! LANL code; ENDF/B-VIII.1 Mn-54 and Os-191 mt24, Pm-145
            ! mt103).  It is treated as a section that does not give the
            ! recoil: one-particle recoil from the last light particle
            ! that has a distribution. (DLA, IAEA, 19 Dec 2026)
            if (mt6no(ii6).eq.0.and.nhv0.gt.0.and.nhvd.eq.0.and.&
              ilp6.gt.0.and.mth.ne.5.and.mth.ne.102.and..not.norec.and.&
              .not.((mth.ge.18.and.mth.le.21).or.mth.eq.38)) then
               write(strng,'(''mf6, mt'',i3,'' gives recoil za='',i6,&
                 &'' with law=0'')') mth,izhv0
               call mess('hinit',strng,&
                 'one-particle recoil approx. used.')
               mt6no(ii6)=ilp6
            endif
            ! the photon-momentum recoil for mt102 is
            ! computed from the first photon subsection (it was taken
            ! from the last subsection, wrong when the recoil is last)
            ! (DLA, IAEA, 5 Oct 2026)
            if (mth.eq.102) then
               if (n4rec102.gt.1) then
                  write(strng,'(''mf6, mt'',i3,'' has'',i3,&
                    &'' photon/recoil (law 4) pairs'')') mth,n4rec102
                  call mess('hinit',strng,&
                    'cascade processed as given: check results')
               endif
               if (ipm102.ne.0) then
                  if (iph102.gt.0) then
                     mt6no(ii6)=iph102
                     if (npho102.gt.1) then
                        write(strng,'(''mf6, mt'',i3,'' has'',i3,&
                          &'' photon subsections'')') mth,npho102
                        call mess('hinit',strng,&
                          'photon momentum from the first one only')
                     endif
                  else
                     write(strng,'(''mf6, mt'',i3,&
                       &'' has no usable recoil and no photons'')') mth
                     call mess('hinit',strng,&
                       'no capture recoil damage from File 6')
                     mt6no(ii6)=0
                  endif
               endif
            endif
            if (nyz6.gt.0) then
               write(strng,'(''mf6 mt'',i3,'':'',i5,'' yields up to'',&
                 &1p,e9.2,'' where mt'',i3,'' is zero'')')&
                 mth,nyz6,yzm,mth
               call mess('hinit',strng,&
                 'yield of the nearest energy with cross section used')
            endif
            if (norec.and.imiss.ne.0) then
               write(strng,'(''mf6, mt'',i3,&
                 &'' does not give recoil za='',i6)') mth,imiss
               call mess('hinit',strng,&
                 'recoil not computed (mtrec<0)')
            endif
            call asend(nend6,0)
         endif
      endif
   enddo
   call afend(nend6,0)
   call amend(nend6,0)
   call atend(nend6,0)
   call repoz(nend6)
   if (mgam.eq.0) write(nsyso,'(/&
     &'' no photon production files...'',&
     &''all photon energy will be deposited locally.'')')

   !--copy endf tape to nscr for use in conbar and gheat
   !--and to nend4 for use in disbar
   !--convert photon transition probability arrays if present
   call repoz(nendf)
   call repoz(nend4)
   call repoz(nscr)
   nsp=1
   nsc=1
   math=1
   call afend(nend4,nscr)
   call findf(matd,1,451,nendf)
   call hconvr(nendf,nend4,nscr)
   call amend(nend4,nscr)
   call atend(nend4,nscr)
   call repoz(nend4)
   call repoz(nscr)
   ! photons lumped in mt3 and partial kermas requested: one weight
   ! per kerma in the scratch records (DLA, IAEA, 18 Dec 2026)
   nk9=0
   if (lk9.and.npk.ge.3) then
      do i=1,ngd
         if (mtgd(i).eq.3) nk9=npk-1
      enddo
   endif
   if (nk9.gt.0) call phrang(nscr)
   call repoz(nendf)

   !--store energy grid of the total cross section.
   call findf(matd,3,1,nin)
   ! common grid: ranges where the cross sections of the tape are zero
   ! (DLA, IAEA, 30 Dec 2026)
   if (tolgr.gt.zero) call hzero(nin)
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   ! weights for the mt3 photons (DLA, IAEA, 18 Dec 2026)
   kw9=npkk
   npkk=npkk+nk9
   ! fixed part of the weights (DLA, IAEA, 24 Dec 2026)
   ka9=npkk
   na9=0
   if (kchk.eq.1) na9=nk9
   npkk=npkk+na9
   ! prompt photons of fission (DLA, IAEA, 24 Dec 2026)
   kb9=npkk
   nb9=0
   if (kchk.eq.1.and.mt458.eq.1) nb9=nk9
   npkk=npkk+nb9
   if (mgam.gt.0) npkk=npkk+3
   if (mgam.eq.0.and.i6.gt.0) npkk=npkk+1
   ! the scratch records have ncrec words (DLA, IAEA, 24 Dec 2026)
   if (npkk.gt.ncrec) call error('heatr',&
     'too many partial kermas with photons lumped in mt3',&
     'scratch record above its length')
   do i=1,npkk
      c(i)=0
   enddo
   call contio(nin,0,0,scr,nb,nw)
   e=0
   call gety1(e,enext,idis,y,nin,scr)
   enext=enext*rup
   efirst=enext
   idnx=0
   allocate(bufo(nbuf))
   ne=0
   nen=1
   ngr=0
   lpas2=.false.
   nopc=0
   ntopc=0
   nrpc=0
   ntrpc=0
   krpc=0
   ! the nodes of the tape are stored first (egt); with tolgr>0 the
   ! candidate nodes are merged with them (hcand), and heatr computes
   ! at all of them (DLA, IAEA, 23 Dec 2026)
   ngt=0
   do while (nen.gt.0)
      ne=ne+1
      test=enext*fact
      if (idnx.gt.0.and.test.gt.e) enext=test
      e=enext
      call gety1(e,enext,idis,y,nin,scr)
      nen=ne
      if (enext.gt.big-big/100) nen=-nen
      call addgt(e)
      if (idis.gt.0.and.idnx.gt.0) idnx=0
      if (idis.gt.0.and.idnx.eq.0) idnx=1
      if (idis.eq.0) idnx=0
   enddo
   if (allocated(kgr)) deallocate(kgr)
   ! the nodes of the tape are kept (DLA, IAEA, 24 Dec 2026)
   if (allocated(etp)) deallocate(etp)
   allocate(etp(max(ngt,1)))
   ntp=ngt
   if (ngt.gt.0) etp(1:ngt)=egt(1:ngt)
   if (tolgr.gt.zero) then
      call hcand(nendf)
      call repoz(nendf)
   endif
   ne=ngt
   do i=1,ne
      e=egt(i)
      c(1)=e
      ! node of the grid for mt5tab (DLA, IAEA, 22 Dec 2026)
      call addgr(e)
      nen=i
      if (i.eq.ne) nen=-nen
      call loada(nen,c,npkk,iold,bufo,nbuf)
   enddo
   elast=e
   ! storage of the model (DLA, IAEA, 23 Dec 2026)
   lqm=tolgr.gt.zero
   if (allocated(qmod)) deallocate(qmod)
   if (allocated(tqv)) deallocate(tqv)
   if (allocated(qtq)) deallocate(qtq)
   if (lqm) then
      nqc=npk
      if (kchk.eq.1) nqc=3*npk-2+ngk
      nqc=nqc+nk9
      ! and their fixed part (DLA, IAEA, 24 Dec 2026)
      if (kchk.eq.1) nqc=nqc+nk9
      ! and the prompt photons of fission (DLA, IAEA, 24 Dec 2026)
      if (kchk.eq.1.and.mt458.eq.1) nqc=nqc+nk9
      allocate(qmod(nqc,ne))
      allocate(tqv(ntq,ne))
      allocate(qtq(ntq,ne))
      qmod=0
      tqv=0
      qtq=0
      dtq=0
   endif
   call tosend(nin,0,0,scr)
   deallocate(bufo)
   deallocate(scr)
   mt303=0
   if (npk.lt.3) return
   do i=3,npk
      if (mtp(i).eq.303) mt303=i
   enddo
   call closz(nscr6)
   return
   end subroutine hinit

   subroutine phless
   !-------------------------------------------------------------------
   ! Diagnostic of the reactions that leave an excited residual
   ! nucleus and have no photon data: neither their own (File 12,
   ! File 13, or a File 6 subsection with zap=0) nor lumped in mt3,
   ! mt4 (for mt51-91), mt103-107 (for their levels) or mt16 (for
   ! mt875-891).  Considered: discrete levels with qm-qi>1 keV and
   ! lr=0, continua (mt91, 649, ..., 849, 891), capture, two-body
   ! charged-particle reactions without levels (mt103-107) and the
   ! multi-particle reactions (mt5, 16, 17, 22, 28, ...).  Levels
   ! with lr>0 (break-up) and residuals with a<=4 are not listed.
   ! The energy balance deposits the photon energy of these
   ! reactions locally (all kkerma), so the total energy is kept
   ! when the photons cannot be transported; the kinematic kerma
   ! (mt443) leaves it out.  A listed level can be isomeric (no
   ! prompt photons).  Only a message: no kerma is changed.
   ! (DLA, IAEA, 18 Oct 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides mess,repoz
   use endf   ! provides endf routines and variables
   ! internals
   integer::i,mt,nb,nw,lr,nr,iat,iar,kind,nn,nc,nfl,nlev
   integer::zc(3),ac(3)
   logical::lph(999),lump
   real(kr)::qm,qi,ex,eth
   character(12)::styp
   character(48)::sest
   character(60)::strng
   real(kr),dimension(:),allocatable::scr
   real(kr),parameter::exmin=1.e3_kr
   real(kr),parameter::tokev=1.e-3_kr

   lph=.false.
   do i=1,ngd
      if (mtgd(i).ge.1.and.mtgd(i).le.999) lph(mtgd(i))=.true.
   enddo
   do i=1,i6p
      if (mt6yp(i).ge.1.and.mt6yp(i).le.999) lph(mt6yp(i))=.true.
   enddo
   if (lph(3)) return
   allocate(scr(npage+50))
   iat=mod(nint(za),1000)
   nfl=0
   nlev=0
   do i=1,n3d
      mt=mt3d(i)
      if (mt.lt.1.or.mt.gt.999) cycle
      kind=0
      iar=iat
      lump=.false.
      if (mt.ge.51.and.mt.le.90) then
         kind=1
         lump=lph(4)
      else if (mt.eq.91) then
         kind=2
         lump=lph(4)
      else if (mt.eq.102) then
         kind=3
         iar=iat+1
      else if (iverf.ge.6.and.mt.ge.600.and.mt.le.849) then
         kind=1
         if (mod(mt,50).eq.49) kind=2
         if (mt.lt.650) then
            lump=lph(103)
         else if (mt.lt.700) then
            iar=iat-1
            lump=lph(104)
         else if (mt.lt.750) then
            iar=iat-2
            lump=lph(105)
         else if (mt.lt.800) then
            iar=iat-2
            lump=lph(106)
         else
            iar=iat-3
            lump=lph(107)
         endif
      else if (iverf.ge.6.and.mt.ge.875.and.mt.le.891) then
         kind=1
         if (mt.eq.891) kind=2
         iar=iat-1
         lump=lph(16)
      else if (mt.ge.103.and.mt.le.107) then
         if (mt.eq.103.and.mt103.eq.0) iar=iat
         if (mt.eq.104.and.mt104.eq.0) iar=iat-1
         if (mt.eq.105.and.mt105.eq.0) iar=iat-2
         if (mt.eq.106.and.mt106.eq.0) iar=iat-2
         if (mt.eq.107.and.mt107.eq.0) iar=iat-3
         if ((mt.eq.103.and.mt103.eq.0).or.(mt.eq.104.and.mt104.eq.0)&
           .or.(mt.eq.105.and.mt105.eq.0).or.(mt.eq.106.and.mt106.eq.0)&
           .or.(mt.eq.107.and.mt107.eq.0)) kind=4
      else if (mt.eq.5) then
         kind=4
         iar=0
      else
         call mulpart(mt,nn,nc,zc,ac)
         if (nn+nc.gt.0) then
            kind=4
            iar=iat+1-nn-sum(ac(1:nc))
         endif
      endif
      if (kind.eq.0) cycle
      if (lph(mt).or.lump) cycle
      if (iat.gt.0.and.mt.ne.5.and.iar.le.4) cycle
      call findf(matd,3,mt,nendf)
      call contio(nendf,0,0,scr,nb,nw)
      call tab1io(nendf,0,0,scr,nb,nw)
      qm=c1h
      qi=c2h
      lr=l2h
      nr=n1h
      eth=scr(7+2*nr)
      ex=qm-qi
      if (lr.ne.0) cycle
      if (kind.eq.1.and.ex.lt.exmin) cycle
      nfl=nfl+1
      if (nfl.eq.1) write(nsyso,'(/&
        &'' reactions without photon data (own, or lumped in mt3,'',&
        &'' mt4, mt103-107, mt16)''/&
        &'' their photon energy is deposited locally by the energy'',&
        &'' balance (all kkerma);''/&
        &'' the kinematic kerma (mt443) leaves it out.'',&
        &'' A level can be isomeric (no prompt photons).''//&
        &''    mt  reaction       threshold           qm           qi'',&
        &''   local photon energy per reaction'')')
      select case (kind)
      case (1)
         styp='level'
         write(sest,'(''ex='',f10.1,'' kev'')') ex*tokev
         nlev=nlev+1
      case (2)
         styp='continuum'
         sest='not estimated (e+q minus emitted particles)'
      case (3)
         styp='capture'
         write(sest,'(''q+e*a/(a+1), q='',f10.1,'' kev'')') qm*tokev
      case default
         styp='multi/2-body'
         sest='not estimated (e+q minus emitted particles)'
      end select
      write(nsyso,'(i6,2x,a12,1p,3e13.4,3x,a)')&
        mt,styp,eth,qm,qi,trim(sest)
   enddo
   if (nfl.gt.0) then
      write(strng,'(i4,'' reactions without photon data ('',i4,&
        &'' levels)'')') nfl,nlev
      call mess('phless',strng,'photon energy deposited locally')
   endif
   deallocate(scr)
   call repoz(nendf)
   return
   end subroutine phless

   subroutine k1pho
   !-------------------------------------------------------------------
   ! kkerma=1: list of the reactions whose kinematic upper limit (the
   ! hmax of nheat used for mt443, and so for mt301, mt318) is the
   ! energy available before the photon correction, hmax = h, while
   ! photons are given for them (own File 12/13, File 6 subsection
   ! with zap=0, or lumped in mt3; for fission also the prompt photon
   ! energy EGP of MT458, which is part of h0).  These reactions are
   ! fission (Files 4/5 or 6), mt103-107 without levels, the continua
   ! mt649, 699, 749, 799, 849 and the multi-particle reactions
   ! (mt11, 16 and 17 for awr<10, 22-45, 108-117, 152-200) given
   ! without File 6.  Their photon energy is in mt443 but the ACE
   ! file also produces those photons: with photon transport it is
   ! counted twice.  hmax is an upper bound (residual in its ground
   ! state), as in LANL NJOY2016.80; kkerma=2 keeps the energy
   ! balance.  Only a message: no kerma is changed.
   ! (DLA, IAEA, 18 Oct 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso,nsyse
   use util   ! provides mess
   ! internals
   integer::i,j,mt,nfl,nlmp
   logical::lph(999),l6,lfis,ok
   character(30)::sph
   character(60)::strng
   real(kr),parameter::ten=10

   lph=.false.
   do i=1,ngd
      if (mtgd(i).ge.1.and.mtgd(i).le.999) lph(mtgd(i))=.true.
   enddo
   do i=1,i6p
      if (mt6yp(i).ge.1.and.mt6yp(i).le.999) lph(mt6yp(i))=.true.
   enddo
   nfl=0
   nlmp=0
   do i=1,n3d
      mt=mt3d(i)
      if (mt.lt.1.or.mt.gt.999) cycle
      lfis=((mt.ge.18.and.mt.le.21).or.mt.eq.38)
      if (lfis.and.mt.eq.18.and.mt19.eq.1) cycle
      l6=.false.
      do j=1,i6
         if (mt6(j).eq.mt) l6=.true.
      enddo
      ok=lfis
      if (.not.l6) then
         if (mt.ge.103.and.mt.le.107) then
            if (mt.eq.103.and.mt103.eq.0) ok=.true.
            if (mt.eq.104.and.mt104.eq.0) ok=.true.
            if (mt.eq.105.and.mt105.eq.0) ok=.true.
            if (mt.eq.106.and.mt106.eq.0) ok=.true.
            if (mt.eq.107.and.mt107.eq.0) ok=.true.
         endif
         if (mt.eq.649.or.mt.eq.699.or.mt.eq.749.or.mt.eq.799.or.&
           mt.eq.849) ok=.true.
         if (mt.eq.11.or.(mt.ge.22.and.mt.le.45.and.mt.ne.38).or.&
           (mt.ge.108.and.mt.le.117).or.(mt.ge.152.and.mt.le.200))&
           ok=.true.
         if ((mt.eq.16.or.mt.eq.17).and.awr.lt.ten) ok=.true.
      endif
      if (.not.ok) cycle
      sph=' '
      if (lph(mt)) then
         sph='own'
      else if (lph(3)) then
         sph='lumped in mt3'
         nlmp=nlmp+1
      else if (lfis.and.mt458.eq.1) then
         sph='egp of mt458 (no photon file)'
      else
         cycle
      endif
      nfl=nfl+1
      if (nfl.eq.1) write(nsyso,'(/&
        &'' kkerma=1: reactions whose kinematic limit (mt443, so'',&
        &'' mt301, and mt318)''/&
        &'' includes their photon energy (upper bound, as LANL'',&
        &'' NJOY2016.80); if the''/&
        &'' ACE file also transports these photons, their energy'',&
        &'' is counted twice.''/&
        &'' kkerma=2 keeps the energy balance.''//&
        &''    mt  photons'')')
      write(nsyso,'(i6,2x,a)') mt,trim(sph)
   enddo
   if (nfl.gt.0) then
      write(strng,'(''kkerma=1:'',i4,'' reactions with photons'',&
        &'' in mt443'')') nfl
      call mess('k1pho',strng,'photons may be counted twice')
   endif
   return
   end subroutine k1pho

   subroutine rec102(a,lep,q,zap,lct6,iok,ekick,ekmax,emx,elim)
   !-------------------------------------------------------------------
   ! Kinematic check of a File 6 LAW=1 recoil distribution
   ! for radiative capture (mt102) at one incident energy.
   ! a is the LIST record [0,E,ND,NA,NW,NEP/E'(1),b(0,1),...].
   ! The photons share the available energy eav=q+e*awr/(awr+1); the
   ! largest kick (one photon with eav) is ekmax=eav**2/(2*(awr+1)*mc2).
   ! The mean kick (CM energy, or lab energy minus e/(awr+1)) must lie
   ! in [ekmax/20, 1.1*ekmax] (1/20 allows cascades of about 20 photons
   ! sharing eav), and the largest secondary energy with nonzero
   ! probability must not exceed 1.1*ekmax (CM) or
   ! 1.1*(sqrt(e/(awr+1))+sqrt(ekmax))**2 (lab).  Frame from LCT (LCT=3:
   ! lab for A>4).  iok=1 passes, iok=0 fails.
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::lep,lct6,iok
   real(kr)::a(*),q,zap,ekick,ekmax,emx,elim
   ! internals
   integer::nd,na,nep,ncyc,k,ib
   logical::lab
   real(kr)::e,en,eav,x0,x1,f0,f1,dx,sn,sd
   real(kr),parameter::zero=0

   e=a(2)
   nd=nint(a(3))
   na=nint(a(4))
   nep=nint(a(6))
   ncyc=na+2
   en=e/(awr+1)
   eav=q+e*awr/(awr+1)
   if (eav.lt.zero) eav=0
   ekmax=eav*eav*rtm/2
   lab=(lct6.eq.1).or.(lct6.eq.3.and.mod(nint(zap),1000).gt.4)
   sn=0
   sd=0
   emx=0
   do k=1,nd
      ib=6+ncyc*(k-1)
      x0=a(ib+1)
      f0=a(ib+2)
      sn=sn+x0*f0
      sd=sd+f0
      if (f0.gt.zero.and.x0.gt.emx) emx=x0
   enddo
   do k=nd+1,nep-1
      ib=6+ncyc*(k-1)
      x0=a(ib+1)
      f0=a(ib+2)
      x1=a(ib+ncyc+1)
      f1=a(ib+ncyc+2)
      dx=x1-x0
      if (lep.eq.1) then
         sn=sn+f0*dx*(x0+x1)/2
         sd=sd+f0*dx
         if (f0.gt.zero.and.x1.gt.emx) emx=x1
      else
         sn=sn+dx*(f0*(2*x0+x1)+f1*(x0+2*x1))/6
         sd=sd+dx*(f0+f1)/2
         if ((f0.gt.zero.or.f1.gt.zero).and.x1.gt.emx) emx=x1
      endif
   enddo
   ekick=0
   if (sd.gt.zero) ekick=sn/sd
   elim=1.1e0_kr*ekmax
   if (lab) then
      ekick=ekick-en
      elim=1.1e0_kr*(sqrt(en)+sqrt(ekmax))**2
   endif
   iok=1
   if (sd.le.zero) iok=0
   if (ekick.lt.ekmax/20.or.ekick.gt.1.1e0_kr*ekmax) iok=0
   if (emx.gt.elim) iok=0
   return
   end subroutine rec102

   subroutine nheat(iold,inew,nscr,nend4,nend6,local)
   !-------------------------------------------------------------------
   ! Calculate contributions to heating from neutron files.
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides error,mess,loada,finda,skiprz,sigfig
   use endf   ! provides endf routines and variables
   ! externals
   integer::iold,inew,nscr,nend4,nend6,local
   ! internals
   integer::nb,nw,npkk,ipk,n6,j6,irec,jrec,last6,new6
   integer::lr,icon,mtd,i,iimt,nmt,na,nwa,nwm,idis
   integer::ipx,irx,ilist,nn,iii,lq0,idx,ii,indxx
   integer::ipfr,irfr,ipnp,irnp,ipgp,irgp
   integer::npkt,intt,isave,npkkk,nwmax,iflag
   integer::i5add
   logical::lopf
   ! light charged particles given in the File 6 section (izg6) and
   ! flag of a reaction with one that is not given (DLA, IAEA,
   ! 24 Dec 2026)
   integer,parameter::ng6mx=60
   integer::ng6,izg6(ng6mx)
   logical::l6ncp
   ! l6cap: none of them is given and the recoil is generated: the
   ! section has what Files 4 and 5 would give
   logical::l6cap
   ! cross section of the reaction at the node, for the model
   ! (DLA, IAEA, 23 Dec 2026)
   real(kr)::sgq
   integer::nnr,ncr,zcr(3),acr(3)
   logical::lf5,lfis
   real(kr)::dfis
   real(kr)::awfac,aw1fac,e,thresh,y,t,qendf,pnue
   real(kr)::qs,q0,h0,ebar,dame,yld,qsave
   real(kr)::elst,yld0,xxx,test,enext,enx,ebal6,h
   real(kr)::ebarp,yldp,yp,hp,damep,ebal6p,hmin,hmax,tt
   real(kr)::hmx,hcv
   real(kr)::qfr,qnp,qgp,efr
   real(kr)::egp9,wb9
   ! mean laboratory energy of the neutron of the current File 6
   ! section at every energy of the grid (-1: not given), for capmul
   ! (DLA, IAEA, 24 Dec 2026)
   real(kr),dimension(:),allocatable::en6n
   real(kr)::hrec,arres
   integer::kgb,kg
   integer::nnres,ncres,zcres(3),acres(3)
   real(kr)::c(ncrec)
   integer::imt(50)
   character(60)::strng,strng1,strng2
   real(kr),dimension(:),allocatable::b
   real(kr),dimension(:),allocatable::a
   real(kr),dimension(:),allocatable::d
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:),allocatable::bufo,bufn
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::efis=15.e6_kr
   real(kr),parameter::fq1=8.07e6_kr
   real(kr),parameter::fq2=1.307e0_kr
   real(kr),parameter::one=1
   real(kr),parameter::ten=10
   real(kr),parameter::qtest=99.e6_kr
   real(kr),parameter::smin=1.e-9_kr
   real(kr),parameter::break1=1.e6_kr
   real(kr),parameter::break2=2.e6_kr
   real(kr),parameter::break3=5.e6_kr
   real(kr),parameter::break4=20.e6_kr
   real(kr),parameter::step1=.2e6_kr
   real(kr),parameter::step2=.5e6_kr
   real(kr),parameter::step3=1.e6_kr
   real(kr),parameter::step4=5.e6_kr
   real(kr),parameter::up=1.1e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::tol=1.e-5_kr

   !--allocate storage
   allocate(b(npage+50))
   nwmax=250000
   allocate(d(nwmax))
   na=500000
   allocate(a(na))
   allocate(scr(npage+50))
   allocate(bufo(nbuf))
   allocate(bufn(nbuf))
   allocate(en6n(max(ne,1)))
   en6n=-1
   awfac=1/awr
   aw1fac=1/(awr+1)
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   ! weights for the mt3 photons (DLA, IAEA, 18 Dec 2026)
   kw9=npkk
   npkk=npkk+nk9
   ! fixed part of the weights (DLA, IAEA, 24 Dec 2026)
   ka9=npkk
   na9=0
   if (kchk.eq.1) na9=nk9
   npkk=npkk+na9
   ! prompt photons of fission (DLA, IAEA, 24 Dec 2026)
   kb9=npkk
   nb9=0
   if (kchk.eq.1.and.mt458.eq.1) nb9=nk9
   npkk=npkk+nb9
   if (mgam.gt.0) npkk=npkk+3
   if (mgam.eq.0.and.i6.gt.0) npkk=npkk+1
   npkkk=0
   do ipk=3,npk
      if (mtp(ipk).eq.442) npkkk=ipk
   enddo
   ! check for requested dame energy calculation
   idame=0
   ipk=2
   do while (idame.eq.0.and.ipk.lt.npk)
      ipk=ipk+1
      if (ldamp(mtp(ipk))) idame=1
   enddo
   ! kkerma>=2: the lower kinematic limits use the recoil energy and
   ! the damage of the reactions (capdam, capmul, disbar, conbar),
   ! which were computed only when a damage partial was requested:
   ! without mt444 in the list the limits were zero there and mt301
   ! came out lower (FENDL-3.2d Mo-95 -37 % at 968 eV, N-14 -4.7 % at
   ! 8.6 MeV).  With kkerma>=2 they are always computed; mt444-447
   ! are written only if requested.  (DLA, IAEA, 25 Dec 2026)
   if (kkerma.ge.2) idame=1
   n6=0
   j6=0
   i6g=0
   i5add=0
   n5t=0
   irec=0
   jrec=0
   last6=0
   new6=0
   ng6=0
   l6ncp=.false.
   l6cap=.false.
   qsave=0
   pnue=0

   !--loop over non-redundant mt-s in file 3.
  105 continue
   call contio(nin,0,0,scr,nb,nw)
   if (mfh.eq.0) go to 300
   if (mth.eq.0) go to 105
   if (mth.eq.3.or.mth.eq.4) go to 110
   if (mth.eq.10) go to 110
   if (mth.eq.26.or.mth.eq.27) go to 110
   if (mth.eq.18.and.mt19.eq.1) go to 110
   if (mth.ge.19.and.mth.le.21.and.mt19.eq.2) go to 110
   if (mth.eq.38.and.mt19.eq.2) go to 110
   if (mth.eq.101) go to 110
   if (mth.eq.103.and.mt103.gt.0) go to 110
   if (mth.eq.104.and.mt104.gt.0) go to 110
   if (mth.eq.105.and.mt105.gt.0) go to 110
   if (mth.eq.106.and.mt106.gt.0) go to 110
   if (mth.eq.107.and.mt107.gt.0) go to 110
   if (mth.eq.16.and.mt16.gt.0) go to 110
   if (iverf.le.5.and.mth.eq.719) go to 110
   if (iverf.le.5.and.mth.eq.739) go to 110
   if (iverf.le.5.and.mth.eq.759) go to 110
   if (iverf.le.5.and.mth.eq.779) go to 110
   if (iverf.le.5.and.mth.eq.799) go to 110
   if (mth.gt.120.and.mth.lt.152) go to 110
   if (mth.gt.200.and.mth.lt.600) go to 110
   zat=c1h
   awrt=c2h
   izat=nint(zat)
   go to 120
  110 continue
   call tosend(nin,0,0,scr)
   go to 105

   !--compute heating from this section.
  120 continue
   ! flags of the File 6 subsection (set at 179) (DLA, IAEA, 24 Dec 2026)
   l6ncp=.false.
   l6cap=.false.
   kcp6=0
   e=0
   call gety1(e,thresh,idis,y,nin,b)
   thresh=sigfig(thresh,7,0)
   t=c1h
   q=c2h
   qendf=q
   lr=l2h
   ! for the damage of a residual that breaks up (DLA, IAEA, 18 Dec 2026)
   lrbk=lr
   qmbk=t
   qibk=q
   ! threshold for the placeholder tables; the Q of mt5 is not that of
   ! its reactions (DLA, IAEA, 21 Dec 2026)
   e0mk=0
   if (q.lt.0.and.mth.ne.5.and.awrt.gt.0) e0mk=-q*(awrt+1)/awrt
   qs=0
   q0=0
   h0=0
   icon=0
   ebar=0
   dame=0
   mtd=mth

   !--check for an endf-6 file 6
   if (j6.gt.0) go to 123
   do i=1,i6
      if (mtd.eq.mt6(i)) go to 121
   enddo
   go to 124
  121 continue
   call findf(matd,6,mtd,nend6)
   call contio(nend6,0,0,scr,nb,nw)
   n6=nint(scr(5))
   lct=nint(scr(4))
   jp=nint(scr(3))
   jpn=mod(jp,10)
   jpp=jp-10*jpn
   if (mth.eq.18 .and. jpn.ne.0) then
      call tosend(nend6,0,0,scr)
      go to 105
   endif
   ! threshold placeholders of its tables (DLA, IAEA, 21 Dec 2026)
   nmrk=0
   if (e0mk.gt.0) then
      call mrktab(nend6,n6)
      call findf(matd,6,mtd,nend6)
      call contio(nend6,0,0,scr,nb,nw)
   endif
   ! fission given in File 6: damage table from the
   ! neutron subsection, then position again at the section start
   ! (DLA, IAEA, 5 Oct 2026)
   nf6=0
   if (idame.gt.0.and.((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38)) then
      call fis6tab(nend6,matd,mtd,za,awr)
      call findf(matd,6,mtd,nend6)
      call contio(nend6,0,0,scr,nb,nw)
   endif
   i6g=i6g+1
   ! one-particle recoil correction for multi-particle emission
   ! also for the upper kinematic limit (DLA, IAEA, 18 Dec 2026)
   nrt=0
   if ((idame.gt.0.or.kchk.ne.0).and.mt6no(i6g).gt.0.and.mtd.ne.5.and.&
     mtd.ne.102.and..not.((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38)) then
      ! the table does not depend on the grid: that of the first pass
      ! is used in the second pass of the common grid
      ! (DLA, IAEA, 23 Dec 2026)
      lopf=.false.
      if (lpas2) call oprback(mtd,mt6no(i6g),lopf)
      if (.not.lopf) then
         call oprtab(nend6,matd,mtd,scr(1),scr(2),lct,n6,mt6no(i6g))
         if (tolgr.gt.zero.and..not.lpas2) call oprkeep(mtd,mt6no(i6g))
      endif
   endif
   ! mt5 residuals without distribution (LAW=0) or not
   ! given: recoil from the momentum balance of the light particles,
   ! added once, in the first subsection processed (DLA, IAEA, 6 Oct 2026)
   n5t=0
   i5add=0
   ! not with mtrec<0 covering mt5 (no recoil computed) (DLA, IAEA, Oct 2026)
   if (mtd.eq.5) then
      if (mtrec.lt.0.and.mtrec1.le.5.and.mtrec2.ge.5) then
         call mess('nheat','mt5 residual recoil model not applied',&
           'mtrec<0: no residual recoil for mt5')
      else
         call mt5tab(nend6,matd,mtd,za,awr,lct,n6,thresh)
         if (n5t.gt.0) i5add=1
      endif
   endif
  123 continue
   j6=j6+1
   if (irec.gt.0.and.mt6no(i6g).gt.0) j6=j6-1
   last6=0
   if (j6.eq.n6.and.irec.gt.0) last6=1
   if (j6.eq.n6.and.mt6no(i6g).eq.0) last6=1
   new6=0
   if (j6.eq.1.and.irec.eq.0) new6=1
   if (new6.eq.1) en6n=-1
  124 continue

   !--adjust fission q to e(in)=0 prompt value
   if ((mth.ge.18.and.mth.le.21).or.mth.eq.38) then
      if (mt458.eq.1) then
         qendf=c458(15)
         q=qendf-qdel
         write(strng1,&
              &'(''changed q from '',1p,e14.6,'' to '',1p,e14.6)')&
              qendf,q
         write(strng2,'(''for mt '',i3,'' by taking out delayed components'')') mth
         call mess('nheat',strng1,strng2)
      else
         q=qendf
         cpoly(0)=q
      endif
   endif

   !--choose appropriate ground state q value.
   !--initialize heating routines.
   !--define neutron yield for this reaction.
   iimt=0
   if (nqa.eq.0) go to 140
   do 130 i=1,nqa
      if (mta(i).ne.mth) go to 130
      qs=qa(i)
      iimt=i
      go to 140
  130 continue
  140 continue
   if (j6.gt.0) go to 175
   ! mt5 is described only in File 6 (ENDF-6); without
   ! File 6 the LANL code treated it as a discrete level (disbar)
   ! (DLA, IAEA, 6 Oct 2026)
   if (mth.eq.5.and.iverf.ge.6) call error('nheat',&
     'mt5 without File 6.',&
     'ENDF-6: mt5 products must be given in File 6.')
   ! continuum reactions without File 6:
   !  - with File 5: conbar, also for mt11 (n,2nd) and for the
   !    multi-particle and multi-neutron reactions mt152-200 and
   !    mt875-891 ((n,5n), ..., (n,2n) to excited states), which the
   !    LANL code sent to capdam as (n,p);
   !  - mt16-50 without File 5 (except fission): capdam -> capmul
   !    (the LANL code stopped in conbar: File 5 not found);
   !  - mt11 without File 5 stays with disbar as before. (DLA, IAEA, Oct 2026)
   call mulpart(mth,nnr,ncr,zcr,acr)
   lf5=.false.
   do i=1,n5mt
      if (mt5l(i).eq.mth) lf5=.true.
   enddo
   lfis=((mth.ge.18.and.mth.le.21).or.mth.eq.38)
   if (lf5.and.(mth.eq.11.or.(mth.ge.152.and.mth.le.200).or.&
     (mth.ge.875.and.mth.le.891))) go to 150
   if (mth.gt.15.and.mth.lt.51) then
      if (.not.lf5.and..not.lfis.and.(ncr.gt.0.or.nnr.ge.2)) go to 170
      go to 150
   endif
   if (mth.gt.100) go to 170
   icon=1
   q0=0
   if (lr.ne.0.and.lr.ne.31) q0=t
   ! inelastic levels of an isomeric target: QM is the energy of the
   ! isomer (ELIS), it was not in the balance (QM=0 for targets in
   ! the ground state) (DLA, IAEA, 17 Dec 2026)
   if (iverf.ge.6.and.mth.ge.51.and.mth.le.91) q0=t
   if (iimt.ne.0) q0=qs
   if (mth.eq.91) go to 160
   yld=1
   ! accomodate neutron producing pseudo-levels
   if (lr.eq.16.or.lr.eq.21.or.lr.eq.24.or.lr.eq.26.or.lr.eq.30) yld=2
   if (lr.eq.17.or.lr.eq.25.or.lr.eq.38) yld=3
   if (lr.eq.37) yld=4
   nwa=na
   call disbar(e,ebar,dame,q,za,awr,nend4,matd,mtd,a,nwa)
   go to 180
  150 continue
   q0=q
   if (iimt.ne.0) q0=qs
  160 continue
   icon=2
   nwm=nwmax
   nwa=na
   call conbar(e,ebar,dame,nendf,nscr,matd,mtd,a,nwa,d,nwm,yld,q)
   go to 180
  170 continue
   if (iverf.le.5.and.mth.ge.700.and.mth.le.799) go to 171
   if (iverf.ge.6.and.mth.ge.600.and.mth.le.849) go to 171
   q0=q
   ! a constant user q is used here too, as the tabulated one: in the
   ! balance and in the recoil (gheat uses it for the capture photons);
   ! it was ignored without a message (DLA, IAEA, 18 Dec 2026)
   if (iimt.ne.0) then
      if (qs.lt.qtest) then
         q0=qs
         q=qs
      endif
   endif
   if (idame.gt.0) call capdam(e,dame,q,za,awr,mtd)
   go to 180
  171 continue
   if (iverf.le.5.and.mth.eq.718) go to 174
   if (iverf.le.5.and.mth.eq.738) go to 174
   if (iverf.le.5.and.mth.eq.758) go to 174
   if (iverf.le.5.and.mth.eq.778) go to 174
   if (iverf.le.5.and.mth.eq.798) go to 174
   if (iverf.ge.6.and.mth.eq.649) go to 174
   if (iverf.ge.6.and.mth.eq.699) go to 174
   if (iverf.ge.6.and.mth.eq.749) go to 174
   if (iverf.ge.6.and.mth.eq.799) go to 174
   if (iverf.ge.6.and.mth.eq.849) go to 174
   ! discrete charged-particle levels
   icon=1
   if (iverf.le.5.and.mth.eq.700) qsave=q
   if (iverf.le.5.and.mth.eq.720) qsave=q
   if (iverf.le.5.and.mth.eq.740) qsave=q
   if (iverf.le.5.and.mth.eq.760) qsave=q
   if (iverf.le.5.and.mth.eq.780) qsave=q
   if (iverf.le.5) q0=qsave
   if (iverf.ge.6) q0=t
   ! constant user q in the balance, as for mt51-91 (DLA, IAEA, 18 Dec 2026)
   if (iimt.ne.0) then
      if (qs.lt.qtest) q0=qs
   endif
   yld=1
   nwa=na
   call disbar(e,ebar,dame,q,za,awr,nend4,matd,mtd,a,nwa)
   go to 180
   ! continuum charged-particle emission
  174 continue
   yld=1
   if (iverf.le.5) q0=qsave
   if (iverf.ge.6) q0=t
   ! constant user q in the balance (DLA, IAEA, 18 Dec 2026)
   if (iimt.ne.0) then
      if (qs.lt.qtest) q0=qs
   endif
   if (idame.gt.0) call capdam(e,dame,q,za,awr,mtd)
   go to 180
   ! file 6 reactions
  175 continue
   nwm=nwmax
   nwa=na
   call sixbar(e,ebar,yld,dame,nend6,a,nwa,nscr,d,nwm,n6,j6,irec,jrec,iflag)
   if (ebar.lt.zero) go to 291
   icon=-1
   q0=t
   if (iimt.ne.0) q0=qs
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) q0=q
  180 continue
   nmt=0
   if (npk.gt.2) call indx(npk,mtp,mt19,mtd,imt,nmt)
   if (icon.lt.0) go to 179
   if (iprint.ne.1) go to 182
   if (qs.ge.qtest) go to 181
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) go to 183
   if (icon.lt.0) go to 179
   if (idame.eq.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,''   q0 ='',1p,e12.4,5x,&
     &''q ='',e12.4/14x,''e'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'')') mtd,q0,qendf
   if (idame.gt.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,''   q0 ='',1p,e12.4,5x,&
     &''q ='',e12.4/14x,''e'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'',8x,''damage'')') mtd,q0,qendf
   go to 182
  183 continue
   if (idame.eq.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,&
     &''   q0= variable fission q''/&
     &14x,''e'',12x,''q0'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'')') mtd
   if (idame.gt.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,&
     &''   q0= variable fission q''/&
     &14x,''e'',12x,''q0'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'',8x,''damage'')') mtd
   if (irec.gt.0.and.icon.lt.0) izap=100
   go to 182
  181 continue
   if (idame.eq.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,''   q0= variable'',5x,&
     &''q ='',e12.4/14x,''e'',10x,''qbar'',10x,''ebar'',9x,&
     &''yield'',10x,''xsec'',7x,''heating'')') mtd,qendf
   if (idame.gt.0) write(nsyso,'(/&
     &'' neutron heating for mt'',i3,''   q0= variable'',5x,&
     &''q ='',e12.4/14x,''e'',10x,''qbar'',10x,''ebar'',9x,&
     &''yield'',10x,''xsec'',7x,''heating'',8x,''damage'')')&
     &mtd,qendf
   go to 182
  179 continue
   izap=nint(zap)
   if (irec.gt.0) then
      if (mod(izat,1000).eq.0) then
         izap=1000*(izat/1000-izap/1000)
      else
         izap=nint(zat+1-zap)
      endif
   endif
   ! light charged particles given in this section; at its last
   ! subsection: does the reaction emit one that is not given?
   ! (DLA, IAEA, 24 Dec 2026)
   if (new6.eq.1) ng6=0
   if (irec.eq.0.and.izap.gt.1000.and.izap.le.2004.and.ng6.lt.ng6mx) then
      ng6=ng6+1
      izg6(ng6)=izap
   endif
   l6ncp=.false.
   l6cap=.false.
   if (last6.eq.1.and.(kchk.ne.0.or.idame.gt.0)) then
      l6ncp=cpng(mtd,izg6,ng6)
      l6cap=l6ncp.and.ng6.eq.0.and.irec.gt.0
      if (l6ncp.and..not.lpas2) then
         write(strng1,'(''mt'',i3,'': charged particle not given in '',&
           &''file 6'')') mtd
         if (l6cap) then
            call mess('nheat',strng1,&
              'limits and damage as for the reaction in files 4 and 5')
         else
            call mess('nheat',strng1,&
              'upper kinematic limit = energy balance before photons')
         endif
      endif
   endif
   if (iprint.ne.1) go to 182
   if (qs.ge.qtest) go to 178
   if (idame.eq.0) write(nsyso,'(/&
     &'' file six heating for mt'',i3,'', particle ='',i6,&
     &5x,''q = '',1p,e12.4/14x,''e'',10x,''ebar'',9x,&
     &''yield'',10x,''xsec'',7x,''heating'')') mtd,izap,q0
   if (idame.gt.0) write(nsyso,'(/&
     &'' file six heating for mt'',i3,'', particle ='',i6,&
     &5x,''q = '',1p,e12.4/14x,''e'',10x,''ebar'',9x,&
     &''yield'',10x,''xsec'',7x,''heating'',8x,''damage'')')&
     mtd,izap,q0
   go to 182
  178 continue
   if (idame.eq.0) write(nsyso,'(/&
     &'' file six heating for mt'',i3,'', particle ='',i6,&
     &5x,''q0 = variable''/&
     &14x,''e'',10x,''qbar'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'')') mtd,izap
   if (idame.gt.0) write(nsyso,'(/&
     &'' file six heating for mt'',i3,'', particle ='',i6,&
     &5x,''q0 = variable''/&
     &14x,''e'',10x,''qbar'',10x,''ebar'',9x,''yield'',10x,&
     &''xsec'',7x,''heating'',8x,''damage'')') mtd,izap
  182 continue
   ipx=2
   irx=1
   ipfr=2
   irfr=1
   ipnp=2
   irnp=1
   ipgp=2
   irgp=1
   elst=0
   ilist=1
   if (icon.eq.0) yld=0
   yld0=0

   !--compute heating for energies in union grid.
   nn=0
  190 continue
   nn=nn+1
   call finda(nn,c,npkk,iold,bufo,nbuf)
   e=c(1)
   e=sigfig(e,9,0)
   if (lqm) then
      cbq(1:nqc)=c(1:nqc)
      sgq=0
   endif
   if (new6.eq.1) c(npkk)=0
   if (mtd.ne.2) go to 193
   if (e.lt.elst.and.nn.lt.ne) go to 193
   if (ilist.gt.ilmax) call error('nheat','storage exceeded.',' ')
   elist(ilist)=e
   elist(ilist+1)=big
   if (e.lt.break1) then
      iii=int(log10(e*(1+small))+small)
      if (log10(e*(1+small)).lt.zero) iii=iii-1
      xxx=ten**iii
      if (2*xxx.gt.e*(1+small).and.e.ge.one*(1-small)) then
         elst=2*xxx
      else if (5*xxx.gt.e*(1+small).and.e.ge.one*(1-small)) then
         elst=5*xxx
      else
         elst=10*xxx
      endif
   else
      test=break4
      test=sigfig(test,9,1)
      if (e.ge.test) elst=step4*int(e/step4+up)
      if (e.lt.test) elst=step3*int(e/step3+up)
      test=break3
      test=sigfig(test,9,1)
      if (e.lt.test) elst=step2*int(e/step2+up)
      test=break2
      test=sigfig(test,9,1)
      if (e.lt.test) elst=step1*int(e/step1+up)
   endif
   elst=elst-elst/10000000
  193 continue
   if (e.lt.thresh) go to 290
   call gety1(e,enext,idis,y,nin,b) ! y is the reaction cross section
   sgq=y
   ! check for energy-dependent q
   if (iimt.gt.0) then
      if (qa(iimt).ge.qtest) then
         lq0=lqs(iimt)
         call terpa(q0,e,enx,idx,qbar(lq0),ipx,irx)
         q=q0
      endif
   endif
   erecv=-1
   xsnow=y
   ebl6=-1
   if (icon.eq.1) call disbar(e,ebar,dame,q,za,awr,&
     nend4,matd,mtd,a,nwa)
   if (icon.eq.2) call conbar(e,ebar,dame,nendf,nscr,matd,mtd,&
     a,nwa,d,nwm,yld,q)
   if (icon.eq.0.and.idame.gt.0) call capdam(e,dame,q,za,awr,mtd)
   ! reaction that gives only its neutron in File 6: the kick of the
   ! charged particles at every cm energy and cosine of the neutron
   ! (getsix, rec6cm) (DLA, IAEA, 24 Dec 2026)
   lcp6=.false.
   if (icon.lt.0.and.irec.gt.0.and.l6cap.and.idame.gt.0) then
      call cpkset(mtd,za,awr,q)
      lcp6=ncpk.gt.0.and.nncp.eq.1
   endif
   if (icon.lt.0)&
     call sixbar(e,ebar,yld,dame,nend6,a,nwa,nscr,d,nwm,n6,j6,irec,jrec,iflag)
   lcp6=.false.
   ! mean energy of the neutron of this section (DLA, IAEA, 24 Dec 2026)
   if (icon.lt.0.and.irec.eq.0.and.izap.eq.1.and.nn.le.size(en6n))&
     en6n(nn)=ebar
   ! one-particle recoil: correction for the other emitted particles (DLA, IAEA)
   ! (not where the kick of the charged particles has been integrated
   ! for the only neutron of the reaction, kcp6) (DLA, IAEA, 24 Dec 2026)
   if (icon.lt.0.and.irec.gt.0.and.nrt.gt.0.and.kcp6.eq.0)&
     dame=dame*oprfac(e)
   ! reaction that gives none of its charged particles in File 6 (only
   ! the neutron; (n,na), (n,np), (n,nd), (n,nt)): damage as for the
   ! same reaction given in Files 4 and 5, capmul (sequential emission,
   ! the charged particle with the LANL method: its kick on the
   ! residual, the partition of the true residual and the damage of the
   ! particle itself).  It was the damage of the recoil generated from
   ! the neutron alone, the charged particle left inside the residual
   ! (same in the LANL code): per reaction 0.65-0.93 of the other
   ! representation for (n,np), 0.35-0.40 for (n,na) (FENDL-3.2d
   ! Cd-110, Ta-181 written in File 6).  (DLA, IAEA, 24 Dec 2026)
   ! With the mean energy of the neutron that the section gives
   ! (DLA, IAEA, 24 Dec 2026)
   ! Not where getsix has integrated the kick over the distribution of
   ! the neutron (kcp6; cm data, LAW=1, one neutron): capmul is left for
   ! the other cases (DLA, IAEA, 24 Dec 2026)
   if (icon.lt.0.and.irec.gt.0.and.l6cap.and.idame.gt.0.and.&
     kcp6.eq.0) then
      if (nn.le.size(en6n)) then
         call capmul(e,dame,q,za,awr,mtd,en6n(nn))
      else
         call capmul(e,dame,q,za,awr,mtd)
      endif
   endif
   if (yld0.eq.zero) yld0=yld
   ! correct fission q for current incident energy
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) then
      if (lfc.eq.0) then     ! thermal point or polynomial
         if (nply.eq.0) then
            q0=cpoly(0)-(yld-yld0)*fq1+fq2*e
            if (mt458.eq.1) then
               h0=hpoly(0)
            else
               h0=q0-ebar*yld
            endif
         else
            q0=cpoly(nply)
            h0=hpoly(nply)
            do i=nply-1,0,-1
               q0=q0*e+cpoly(i)
               h0=h0*e+hpoly(i)
            enddo
         endif
         pnue=q0-h0
      else                   ! tabulated
         if (etabmax.lt.e.and.((abs(etabmax-e)/etabmax).gt.tol)) then
            write(strng,'(''upper energy tabulated fission q components'',&
               &'' is too low.'')')
            call error('nheat',strng,' ')
         endif
         if (ifc1.eq.1) then
            call terpa(qfr,e,enx,idx,afr,ipfr,irfr)
         else
            qfr=c458(1)
         endif
         if (ifc2.eq.1) then
            call terpa(qnp,e,enx,idx,anp,ipnp,irnp)
         else
            qnp=c458(3)-(yld-yld0)*fq1+fq2*e
         endif
         if (ifc4.eq.1) then
            call terpa(qgp,e,enx,idx,agp,ipgp,irgp)
         else
            qgp=c458(7)
         endif
         pnue=qnp
         h0=qfr+qgp
         q0=h0+pnue
      endif
      q0=q0-e
   endif
   if (icon.ge.0) then
      ebal6=0
      dame=dame*y
      if ((mtd.lt.18.or.mtd.gt.21).and.mtd.ne.38) then
         h=(e+q0-ebar*yld)*y
      else
         h=h0*y
      endif
   else
      if ((mtd.lt.18.or.mtd.gt.21).and.mtd.ne.38) then
         h=ebar*yld*y
      else
         h=h0*y
         ! fission photons given in File 6: their energy, not the
         ! prompt fission energy (DLA, IAEA, 17 Dec 2026)
         if (izap.eq.0) h=ebar*yp6*y
      endif
      dame=dame*y
      c(npkk)=c(npkk)+h
      if (izap.eq.0) c(npkk-1)=c(npkk-1)+h
      if (izap.eq.0.and.npkkk.gt.0) c(npkkk)=c(npkkk)+h
      if (izap.eq.1) h=0
      if (izap.eq.0.and.local.eq.0) h=0
      ! kkerma=3: photons given in File 6 for this group
      if (izap.eq.0.and.ngk.gt.0.and.y.gt.zero) then
         kg=kgrp(mtd)
         if (kg.gt.0) then
            lgph(kg)=.true.
            c(3*npk-2+14+kg)=c(3*npk-2+14+kg)+ebar*yld*y
         endif
      endif
      if (izap.le.1) dame=0
      ! recoil of the mt5 residuals without distribution
      ! (DLA, IAEA, 6 Oct 2026)
      if (i5add.eq.1.and.irec.eq.0) then
         h=h+mt5hm(e)*y
         dame=dame+mt5dm(e)*y
      endif
      ebal6=0
      if (last6.eq.1.and.mth.ne.5.and.mth.ne.102)&
        ebal6=(e+q0)*y-c(npkk)
      if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) ebal6=0
   endif
   if (mtd.ge.46.and.mtd.le.49) then
      ! treat second neutron from sequential (n,2n), mt=46-49.
      if (qs.ge.zero) call error('nheat',&
        'binding energy for sequential n2n needed.',' ')
      h=(qs-ebar)*y
   endif
   ! fission: damage per fission dfis, the same for File 5
   ! and File 6; with File 6 the heating h0 and the damage are counted
   ! once, in the first subsection (the LANL code added h0 once for
   ! every non-neutron subsection, e.g. 4 times with the ternary p, t,
   ! alpha and the one-particle recoil, and built a recoil from the last
   ! particle of the section). (DLA, IAEA, 5 Oct 2026)
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) then
      if (icon.lt.0) then
         ebal6=0
         h=0
         dfis=0
         if (j6.eq.1.and.irec.eq.0) then
            h=h0*y
            if (idame.gt.0) dfis=fis6dm(e)
         endif
         ! prompt fission photons given in File 6 are transported:
         ! out of the heating, as those of Files 12 and 13
         ! (DLA, IAEA, 17 Dec 2026)
         if (izap.eq.0.and.local.eq.0) h=h-ebar*yp6*y
         dame=dfis*y
      endif
   endif

   ! test quantities of the selection of nodes (DLA, IAEA, 23 Dec 2026)
   if (lqm) call tqacc(mtd,icon,irec,izap,yld,ebar,y,h)

   !--accumulate total and partial heating factors.
   c(2)=c(2)+h+ebal6
   ! kkerma=3: group balances and cross sections (DLA, IAEA, 2 Nov 2026)
   if (ngk.gt.0) then
      kgb=3*npk-2
      kg=kgrp(mtd)
      if (kg.gt.0) c(kgb+3*kg-2)=c(kgb+3*kg-2)+h+ebal6
      if (mtd.ne.2) c(kgb+10)=c(kgb+10)+h+ebal6
      if (icon.ge.0.or.last6.eq.1) then
         if (mtd.ne.2) c(kgb+14)=c(kgb+14)+y
         if (lchrg(mtd)) c(kgb+13)=c(kgb+13)+y
      endif
   endif
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) ebar=pnue/yld
   ebarp=sigfig(ebar,9,0)
   yldp=sigfig(yld,9,0)
   yp=sigfig(y,9,0)
   hp=sigfig(h,9,0)
   damep=sigfig(dame,9,0)
   ebal6p=sigfig(ebal6,9,0)
   if (iprint.ne.1.or.abs(e-elist(ilist)).gt.small*e&
     .or.y.le.smin) go to 199
   if (qs.ge.qtest) go to 198
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) go to 198
   if (idame.eq.0) then
      write(nsyso,'(1x,1p,7e14.4)') e,ebarp,yldp,yp,hp
   else
      write(nsyso,'(1x,1p,7e14.4)') e,ebarp,yldp,yp,hp,damep
   endif
   go to 199
  198 continue
   if (idame.eq.0) then
      write(nsyso,'(1x,1p,7e14.4)') e,q0,ebarp,yldp,yp,hp
   else
      write(nsyso,'(1x,1p,7e14.4)') e,q0,ebarp,yldp,yp,hp,damep
   endif
  199 continue
   if (abs(ebal6).ge.100*y) then
      if (iprint.eq.1.and.abs(e-elist(ilist)).le.small*e&
        .and.y.gt.smin) then
         if (qs.lt.qtest) then
            write(nsyso,'(53x,''ebal'',1p,e14.4)') ebal6p
         else
            write(nsyso,'(67x,''ebal'',1p,e14.4)') ebal6p
         endif
      endif
   endif
   if (nmt.ne.0) then
      ! partial kermas
      do ii=1,nmt
         indxx=imt(ii)
         if (ldamp(mtp(indxx))) c(indxx)=c(indxx)+dame
         if (.not.lspec(mtp(indxx))) c(indxx)=c(indxx)+h+ebal6
      enddo
   endif

   !--compute kinematic limits on heating, if desired.
   if (kchk.eq.0) then
      ! weight for the mt3 photons: the heating of the reaction (no
      ! kinematic limits here); with File 6, the energy that its
      ! products do not carry (DLA, IAEA, 18 Dec 2026)
      if (nk9.gt.0.and.icon.ge.0)&
        call k9acc(c,h,zero,zero,mtd,e,imt,nmt)
      if (nk9.gt.0.and.icon.lt.0)&
        call k9acc(c,ebal6,zero,zero,mtd,e,imt,nmt)
      go to 290
   endif
   if (icon.lt.0) go to 275
   if (mtd.ne.2) go to 215
   hmin=h
   hmax=hmin
   go to 285
  215 continue
   if (mtd.ne.102) go to 220
   hmin=y*e*aw1fac
   tt=q+awr*e*aw1fac
   hmax=hmin+y*tt*tt*rtm/2
   go to 285
  220 continue
   if (mtd.ge.51.and.mtd.lt.91) go to 221
   if (iverf.le.5.and.mtd.ge.700.and.mtd.lt.718) go to 221
   if (iverf.le.5.and.mtd.ge.720.and.mtd.lt.738) go to 221
   if (iverf.le.5.and.mtd.ge.740.and.mtd.lt.758) go to 221
   if (iverf.le.5.and.mtd.ge.760.and.mtd.lt.778) go to 221
   if (iverf.le.5.and.mtd.ge.780.and.mtd.lt.798) go to 221
   if (iverf.ge.6.and.mtd.ge.600.and.mtd.lt.649) go to 221
   if (iverf.ge.6.and.mtd.ge.650.and.mtd.lt.699) go to 221
   if (iverf.ge.6.and.mtd.ge.700.and.mtd.lt.749) go to 221
   if (iverf.ge.6.and.mtd.ge.750.and.mtd.lt.799) go to 221
   if (iverf.ge.6.and.mtd.ge.800.and.mtd.lt.849) go to 221
   go to 230
  221 continue
   hmin=(e+q-ebar*yld)*y
   hmin=(e+q-ebar*yld)*y
   hmax=hmin
   if (lr.ne.0.and.lr.ne.31) hmax=(e+q0-ebar*yld)*y
   go to 285
  230 continue
   if (mtd.ne.91) go to 240
   hmin=y*(e+ebar)*awfac
   hmax=hmin
   if (lr.ne.0.and.lr.ne.31) hmax=(e+q0-ebar)*y
   go to 285
  240 continue
   if (mtd.lt.103) go to 250
   hmin=y*e*awfac
   hmax=h
   go to 285
  250 continue
   if (mtd.ne.18.and.mtd.ne.20.and.mtd.ne.21.and.mtd.ne.38) go to 260
   hmin=y*(e+q0-ebar*yld/2-efis)
   hmax=h
   go to 285
  260 continue
   test=10
   if (mtd.ne.16.or.awr.lt.test) go to 265
   hmin=0
   ! upper limit: recoil of the residual with the momentum of the two
   ! neutrons, emitted independently and isotropically in the
   ! laboratory (the LANL formula, e+ebar, has the momentum of one
   ! neutron) (DLA, IAEA, 18 Dec 2026)
   hmax=y*(e+2*ebar)/(awr-1)
   if (hmax.gt.h) hmax=h
   go to 285
  265 continue
   test=10
   if (mtd.ne.17.or.awr.lt.test) go to 270
   hmin=0
   ! three neutrons (the LANL formula, e+2*ebar, has two)
   ! (DLA, IAEA, 18 Dec 2026)
   hmax=y*(e+3*ebar)/(awr-2)
   if (hmax.gt.h) hmax=h
   go to 285
  270 continue
   hmin=0
   hmax=h
   go to 285
  275 continue
   hmin=h
   hmax=h
   ! recoil generated for a reaction that emits several particles
   ! (one-particle recoil): the upper limit takes the mean recoil
   ! energy of the independent emission of all of them (factor of
   ! oprtab, not below 1); the lower limit keeps the one-particle
   ! value (DLA, IAEA, 18 Dec 2026)
   if (irec.gt.0.and.nrt.gt.0) hmax=h*max(one,oprhef(e))
   ! reaction that emits a light charged particle which the section
   ! does not give ((n,np), (n,na), (n,nd), (n,nt) with only the
   ! neutron): its energy is part of ebal6, the energy that the
   ! products given do not carry, and is deposited locally: the upper
   ! limit is the energy balance before the photons, as for the same
   ! reaction given in Files 4 and 5 (hmax=h above).  It was the
   ! generated recoil alone, as in the LANL code: FENDL-3.2d Cd-110
   ! mt22-33 written in File 6, mt443 10.6 % below the same data in
   ! Files 4 and 5 at 20 MeV.  The lower limit keeps the recoil (the
   ! energy of the particle is not a kinematic bound).
   ! (DLA, IAEA, 24 Dec 2026)
   if (l6ncp.and.last6.eq.1.and.ebal6.gt.zero) hmax=max(hmax,h+ebal6)
  285 continue
   ! no lower kinematic limit for fission. Its heating
   ! comes from MF1/MT458 (h0 = EFR+EGP), not from an energy balance,
   ! and the prompt-photon energy is removed afterwards when photons
   ! are given (MF12-15, MT18); hmin=h (MF6) or the old estimate
   ! y*(e+q0-ebar*yld/2-efis) made kkerma=2 raise MT318 and MT301
   ! (U-235, U-238 +3.9 %, U-234 up to +60 % at 200 MeV) and gave
   ! kkerma=0 warnings (DLA, IAEA, 11 Oct 2026)
   ! 14 Oct 2026: lower limit y*EFR, the kinetic energy of the fission
   ! products (MF1/MT458, polynomial or table at e, kept in [0,h0]),
   ! always deposited locally; the prompt-gamma part EGP is not in the
   ! limit, so photons given in mt18 or lumped in mt3 cannot make it
   ! too high.  Without MT458: no lower limit (DLA, IAEA, 14 Oct 2026)
   ! 16 Oct 2026: EFR decreases with e (the total kinetic energy of
   ! the products falls as symmetric fission grows; Madland, Nucl.
   ! Phys. A 772 (2006) 113: -0.266 (U-235), -0.323 (U-238), -0.457
   ! (Pu-239) MeV/MeV).  Where MT458 does not give it decreasing
   ! (thermal constants, a polynomial past its minimum, the flat end
   ! of a table) the limit is continued above e* with a slope above
   ! the steepest one, EFR(e*)-efrslp*(e-e*), so that a constant
   ! EFR0 does not exceed the balance of a good evaluation at high e
   ! (e* from hinit) (DLA, IAEA, 16 Oct 2026).  efrslp=0.50 (was
   ! 0.46, the Pu-239 slope): upper bound for all actinides, margin
   ! for the fit uncertainty and for nuclides without systematics;
   ! kkerma=2: mt301 lower by at most 9.4e-4 (ENDF/B-VIII.1 Pu-240),
   ! mt444 unchanged (DLA, IAEA, 17 Oct 2026)
   ! prompt photon energy of fission (EGP of MF1/MT458, polynomial or
   ! table at e) x cross section: what fission gives to the photons
   ! lumped in mt3 before the free part of the weights (k9acc); h=0 in
   ! the MF6 subsections after the first one (DLA, IAEA, 24 Dec 2026)
   wb9=0
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) then
      hmin=0
      if (mt458.eq.1) then
         if (lfc.eq.0) then
            efr=c458(1+nply*18)
            egp9=c458(7+nply*18)
            do i=nply-1,0,-1
               efr=efr*e+c458(1+i*18)
               egp9=egp9*e+c458(7+i*18)
            enddo
         else
            efr=qfr
            egp9=qgp
         endif
         if (h.gt.zero) wb9=y*max(zero,egp9)
         if (e.gt.efrs) efr=efrst-efrslp*(e-efrs)
         ! h=0 in the MF6 subsections after the first one (h0 counted
         ! once): no limit added there
         efr=max(zero,min(efr,h0))
         if (h.gt.zero) hmin=min(y*efr,h)
      endif
   endif
   ! kkerma=2, the lower limit of each reaction is not
   ! below its damage energy, dame = y*D(E_R) <= y*E_R <= kerma of the
   ! reaction (Lindhard D(x) <= x), so that mt301 >= mt444 and every
   ! partial kerma >= its damage by construction.  The LANL hmin is 0
   ! for (n,2n), (n,3n) with A >= 10 and only the centre-of-mass
   ! motion for mt103-107 (ENDF/B-VIII.1 Au-197 at 12-30 MeV: floor
   ! 12 % below mt444).  Capture is excluded (its limit is set in
   ! gheat from the photon kicks, 18 Oct 2026).  The upper limits of the
   ! listing are raised where needed; mt443 keeps hmax.
   ! (DLA, IAEA, 18 Oct 2026)
   ! kkerma=2: the lower limit is not below the kinetic energy of the
   ! residual nucleus (recoil), er >= D(er), nor below the damage:
   ! from capdam, capmul and disbar (same kinematics as the damage;
   ! the energy of the emitted charged particles is not in the limit,
   ! the barrier model of capdam/capmul is not a kinematic bound); for
   ! the neutron-only continua (conbar) the energy of the residual whose
   ! mean damage is dame, er=D**-1(dame/y) <= <er> (Lindhard D concave,
   ! one recoil species); otherwise (File 6, whose limit h already has
   ! the recoils, continua with charged particles, fission) the damage
   ! as before.
   ! (DLA, IAEA, 2 Nov 2026)
   hmx=hmax
   if (kkerma.ge.2.and.mtd.ne.102) then
      hrec=dame
      if (icon.ge.0.and.y.gt.zero.and.&
        (mtd.lt.18.or.mtd.gt.21).and.mtd.ne.38) then
         if (erecv.ge.zero) then
            hrec=max(hrec,erecv*y)
         else if (icon.eq.2.and.dame.gt.zero) then
            call mulpart(mtd,nnres,ncres,zcres,acres)
            if (ncres.eq.0) then
               if (nnres.eq.0.and.(mtd.eq.4.or.mtd.eq.91.or.&
                 (mtd.ge.51.and.mtd.lt.91))) nnres=1
               if (nnres.gt.0) then
                  arres=awr+1-nnres
                  hrec=max(hrec,y*erinv(dame/y,real(nint(za/1000),kr),&
                    arres,real(nint(za/1000),kr),awr))
               endif
            endif
         endif
      endif
      if (hrec.gt.hmin) then
         hmin=hrec
         hmx=max(hmax,hmin)
      endif
   endif
   ! kkerma=3: group limits (DLA, IAEA, 2 Nov 2026)
   if (ngk.gt.0.and.kchk.eq.1) then
      kgb=3*npk-2
      kg=kgrp(mtd)
      ! energy of the conversion electrons of the discrete levels (lo=2,
      ! lg=2), deposited locally: part of the upper limit, not of mt443
      ! (DLA, IAEA, 3 Nov 2026)
      hcv=0
      ! once per reaction (last File 6 subsection)
      if (mtd.ge.1.and.mtd.le.999.and.(icon.ge.0.or.last6.eq.1))&
        hcv=econv(mtd)*y
      if (kg.gt.0) then
         c(kgb+3*kg-1)=c(kgb+3*kg-1)+hmin
         c(kgb+3*kg)=c(kgb+3*kg)+hmx+hcv
      endif
      if (mtd.ne.2) then
         c(kgb+11)=c(kgb+11)+hmin
         c(kgb+12)=c(kgb+12)+hmx+hcv
      endif
   endif
   npkt=npk-1
   if (kchk.ne.1) go to 283
   c(2+npkt)=c(2+npkt)+hmin
   c(2+2*npkt)=c(2+2*npkt)+hmx
  283 continue
   ! weight for the mt3 photons: heating above the lower limit (with
   ! File 6, the energy that its products do not carry)
   ! (DLA, IAEA, 18 Dec 2026)
   ! and above the upper limit: the photons it must emit
   ! (DLA, IAEA, 24 Dec 2026)
   ! fission: its prompt photon energy from MF1/MT458
   ! (DLA, IAEA, 24 Dec 2026)
   if (nk9.gt.0)&
     call k9acc(c,h+ebal6-hmin,h+ebal6-hmx,wb9,mtd,e,imt,nmt)
   if (nmt.eq.0) go to 290
   do 286 ii=1,nmt
   indxx=imt(ii)
   if (mtp(indxx).eq.442) go to 286
   if (mtp(indxx).eq.443) go to 284
   if (ldamp(mtp(indxx))) go to 286
   if (kchk.ne.1) go to 286
   c(indxx+npkt)=c(indxx+npkt)+hmin
   c(indxx+2*npkt)=c(indxx+2*npkt)+hmx
   go to 286
  284 continue
   c(indxx)=c(indxx)+hmax
  286 continue

   !--store results on scratch and go to next energy.
  290 continue
   if (lqm) call qacc(nn,c,sgq)
   intt=nn
   if (intt.eq.ne) intt=-intt
   call loada(intt,c,npkk,inew,bufn,nbuf)
   if (e.eq.elist(ilist)) ilist=ilist+1
   if (nn.lt.ne) go to 190
   if (i5add.eq.1.and.irec.eq.0) i5add=0

   !--for file 6, loop over subsections
   isave=iold
   iold=inew
   inew=isave
  291 continue
   if (j6.ge.n6) then
      ! make sure we're at the end of section (will not be so if
      ! there was no particle distribution for the last subsection
      ! in this section).
      if (ebar.lt.zero) then
         call tosend(nin,0,0,b)
         call skiprz(nin,-1)
      endif
      go to 296
   endif
   call skiprz(nin,-2)
   call findf(matd,3,mtd,nin)
   go to 297
  296 continue
   if (j6.eq.0) go to 297
   if (irec.gt.0.and.mt6no(i6g).gt.0) go to 293
   if (iprint.eq.1.and.i6g.gt.0.and.izap.ne.0.and.iflag.eq.0)&
     write(nsyso,'(/''   no explicit file 6 photon production for mt'',i3)')&
     mtd
   if (mt6no(i6g).ne.0) then
      if (mth.ne.102 ) write(nsyso,'(/&
        &''   generating recoil with one-particle approx.'')')
      if (mth.eq.102 ) write(nsyso,'(/&
        &''   generating recoil from photon momentum.'')')
      irec=mt6no(i6g)
      call skiprz(nin,-2)
      call findf(matd,3,mtd,nin)
      go to 297
   endif
  293 continue
   irec=0
   jrec=0
   j6=0
   n6=0
  297 continue
   go to 105

   !--nheat is finished.
  300 continue
   deallocate(b)
   deallocate(d)
   deallocate(a)
   deallocate(scr)
   deallocate(bufn)
   deallocate(bufo)
   deallocate(en6n)
   call skiprz(nin,-4)
   return
   end subroutine nheat

   subroutine phrang(nscr)
   !-------------------------------------------------------------------
   ! Range of incident energy where each reaction has its own photon
   ! data in Files 12 and 13 (from the last zero before the first yield
   ! or production cross section above zero to the first zero after
   ! the last one, as gheat takes them); the whole range for the
   ! reactions with photons in File 6.  (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides repoz,sigfig
   ! externals
   integer::nscr
   ! internals
   integer::nb,nw,i,jdis,mt
   real(kr)::e,enxt,y,el,elow,ehigh,test
   real(kr),dimension(:),allocatable::scr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::zero=0

   eplo=big
   ephi=0
   do i=1,i6p
      if (mt6yp(i).ge.1.and.mt6yp(i).le.999) then
         eplo(mt6yp(i))=0
         ephi(mt6yp(i))=big
      endif
   enddo
   allocate(scr(npage+50))
   call repoz(nscr)
   test=big-big/100
   do
      call contio(nscr,0,0,scr,nb,nw)
      if (math.lt.0) exit
      if (math.eq.0.or.mfh.eq.0.or.mth.eq.0) cycle
      if (mfh.lt.12) then
         call tofend(nscr,0,0,scr)
         cycle
      endif
      if (mfh.gt.13) exit
      mt=mth
      if (mt.lt.1.or.mt.gt.999.or.mt.eq.460) then
         call tosend(nscr,0,0,scr)
         cycle
      endif
      e=0
      call gety1(e,enxt,jdis,y,nscr,scr)
      e=enxt
      el=sigfig(e,7,0)
      elow=big
      ehigh=0
      do while (e.lt.test)
         call gety1(e,enxt,jdis,y,nscr,scr)
         if (y.gt.zero.and.e.lt.elow) elow=el
         if (y.gt.zero) ehigh=0
         if (ehigh.eq.zero.and.y.eq.zero) ehigh=sigfig(e,7,0)
         el=sigfig(e,7,0)
         e=enxt
      enddo
      if (ehigh.eq.zero) ehigh=sigfig(e,7,0)
      if (elow.lt.big) then
         if (elow.lt.eplo(mt)) eplo(mt)=elow
         if (ehigh.gt.ephi(mt)) ephi(mt)=ehigh
      endif
      call tosend(nscr,0,0,scr)
   enddo
   call repoz(nscr)
   deallocate(scr)
   return
   end subroutine phrang

   logical function ownph(mt,e)
   !-------------------------------------------------------------------
   ! True if reaction mt has its own photon data at incident energy e:
   ! given for mt, or for the sum it belongs to (mt4 for the levels
   ! 51-91, mt18 for the fission chances, mt103-107 for the charged-
   ! particle levels, mt16 for mt875-891).  (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides iverf
   integer::mt,mp
   real(kr)::e
   real(kr),parameter::small=1.e-10_kr

   ownph=.false.
   if (mt.lt.1.or.mt.gt.999) return
   if (e.ge.eplo(mt)*(1-small).and.e.le.ephi(mt)*(1+small)) ownph=.true.
   mp=0
   if (mt.ge.51.and.mt.le.91) mp=4
   if (mt.eq.19.or.mt.eq.20.or.mt.eq.21.or.mt.eq.38) mp=18
   if (mt.ge.875.and.mt.le.891) mp=16
   if (iverf.ge.6) then
      if (mt.ge.600.and.mt.le.649) mp=103
      if (mt.ge.650.and.mt.le.699) mp=104
      if (mt.ge.700.and.mt.le.749) mp=105
      if (mt.ge.750.and.mt.le.799) mp=106
      if (mt.ge.800.and.mt.le.849) mp=107
   else
      if (mt.ge.700.and.mt.le.719) mp=103
      if (mt.ge.720.and.mt.le.739) mp=104
      if (mt.ge.740.and.mt.le.759) mp=105
      if (mt.ge.760.and.mt.le.779) mp=106
      if (mt.ge.780.and.mt.le.799) mp=107
   endif
   if (mp.gt.0) then
      if (e.ge.eplo(mp)*(1-small).and.e.le.ephi(mp)*(1+small))&
        ownph=.true.
   endif
   return
   end function ownph

   subroutine k9acc(c,w,wf,wb,mtd,e,imt,nmt)
   !-------------------------------------------------------------------
   ! Weight of reaction mtd for the photons lumped in mt3: w = its
   ! energy-balance heating above its lower kinematic limit, that is,
   ! the largest photon energy it can give (for a reaction with File 6
   ! without photons, the energy that its products do not carry).
   ! Summed for all the
   ! reactions (c(kw9+1)) and for each partial kerma requested
   ! (c(kw9+i-1) for mtp(i)).  Elastic scattering, capture when it has
   ! no photon data at all (it takes its share first, gheat) and the
   ! reactions with their own photon data at this energy have no
   ! weight.  (DLA, IAEA, 18 Dec 2026)
   ! wf = its energy-balance heating above its UPPER kinematic limit:
   ! the photon energy it must emit (fixed part of the weight, not
   ! above w): the whole weight for the reactions whose products are
   ! all known (levels, mt91, (n,2n), (n,3n), File 6 with all its
   ! products), zero for those that emit charged particles which the
   ! evaluation does not describe (upper limit = energy balance).
   ! Stored after the weights when the limits are computed (na9>0).
   ! (DLA, IAEA, 24 Dec 2026)
   ! wb = prompt photon energy of fission from MF1/MT458 (zero for the
   ! other reactions): the part of the weight above the fixed part,
   ! not above wb, is stored in a third block (nb9>0) and given
   ! before the free part.  (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd,imt(*),nmt
   real(kr)::c(*),w,wf,wb,e
   ! internals
   integer::ii,indxx
   real(kr)::a,b
   real(kr),parameter::zero=0
   real(kr),parameter::big=1.e10_kr

   if (w.le.zero) return
   if (mtd.lt.4.or.mtd.gt.999) return
   ! capture without any photon data takes its share first (gheat)
   if (mtd.eq.102.and.eplo(102).ge.big) return
   if (ownph(mtd,e)) return
   c(kw9+1)=c(kw9+1)+w
   a=0
   if (na9.gt.0) a=max(zero,min(w,wf))
   if (na9.gt.0) c(ka9+1)=c(ka9+1)+a
   b=0
   if (nb9.gt.0) b=max(zero,min(w-a,wb))
   if (nb9.gt.0) c(kb9+1)=c(kb9+1)+b
   do ii=1,nmt
      indxx=imt(ii)
      if (.not.lspec(mtp(indxx))) then
         c(kw9+indxx-1)=c(kw9+indxx-1)+w
         if (na9.gt.0) c(ka9+indxx-1)=c(ka9+indxx-1)+a
         if (nb9.gt.0) c(kb9+indxx-1)=c(kb9+indxx-1)+b
      endif
   enddo
   return
   end subroutine k9acc

   logical function lhidp(mt)
   !-------------------------------------------------------------------
   ! Internal partial of kkerma>=2: used by the rules, not requested,
   ! not written to the tape.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   integer::mt
   integer::i
   lhidp=.false.
   do i=1,nhid
      if (mthid(i).eq.mt) lhidp=.true.
   enddo
   return
   end function lhidp

   logical function lspec(mt)
   !-------------------------------------------------------------------
   ! Special partials: 442 photon ev-barns, 443 kinematic kerma,
   ! 444-447 damage.  Every other partial is a heating (300+MT or a
   ! group); before, every partial >= 444 was taken as damage, so
   ! that 300+MT of MT152-200 and MT600-699 gave the damage of the
   ! reaction (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   integer::mt
   lspec=mt.ge.442.and.mt.le.447
   return
   end function lspec

   logical function ldamp(mt)
   !-------------------------------------------------------------------
   ! Damage partials 444-447 (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   integer::mt
   ldamp=mt.ge.444.and.mt.le.447
   return
   end function ldamp

   subroutine indx(npk,mtp,mt19,mt,imt,nmt)
   !-------------------------------------------------------------------
   ! Find the index of a given MT in the stored desired MT array.
   ! Heating identifiers
   !     300 + MT for reaction
   ! Special values allowed are
   !     303=nonelastic (all but MT2)
   !     304=inelastic (MT51-91)
   !     316=(n,2n), also given by levels (MT875-891)
   !     318=fission (MT18 or MT19-21 and MT38)
   !     401=disappearance (MT102-120, 155, 182, 191-193, 197)
   !     442=total photon ev-barns in kerma
   !     443=kinematic kerma
   ! Damage energy identifiers
   !     444=total
   !     445=elastic
   !     446=inelastic (MT51-MT91)
   !     447=total capture (MT102-MT120, 155, 182, 191-193, 197)
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   use endf ! provides iverf
   ! externals
   integer::npk,mtp(*),mt19,mt,imt(*),nmt
   ! internals
   integer::i,mtpi,iflag
   logical::ldis

   ! neutron disappearance reactions that ENDF-102 adds to MT102-117
   ! (MT101), and (n,2n) given by levels (DLA, IAEA, 19 Dec 2026)
   ldis=mt.eq.155.or.mt.eq.182.or.(mt.ge.191.and.mt.le.193).or.&
     mt.eq.197
   nmt=0
   if (npk.lt.3) return
   do i=3,npk
      mtpi=mtp(i)
      iflag=0
      if (mtpi.eq.442) iflag=1
      if (mtpi.eq.443) iflag=1
      if (mtpi.eq.444) iflag=1
      if (mtpi.eq.445.and.mt.eq.2) iflag=1
      if (mtpi.eq.446.and.mt.ge.51.and.mt.le.91) iflag=1
      if (mtpi.eq.447.and.mt.ge.102.and.mt.le.120) iflag=1
      if (mtpi.eq.447.and.ldis) iflag=1
      if (mtpi.eq.316.and.mt.ge.875.and.mt.le.891) iflag=1
      if (iverf.lt.6) then
         if (mtpi.eq.447.and.mt.ge.700.and.mt.le.799) iflag=1
      else
         if (mtpi.eq.447.and.mt.ge.600.and.mt.le.849) iflag=1
      endif
      if (mtpi.eq.303.and.mt.ne.2.and.mt.ne.3) iflag=1
      if (mtpi.eq.304.and.mt.ge.51.and.mt.le.91) iflag=1
      if (mtpi.eq.318) then
         if (mt19.eq.0.and.mt.eq.18) iflag=1
         if (mt19.eq.1.and.(mt.eq.19.or.&
           mt.eq.20.or.mt.eq.21.or.mt.eq.38)) iflag=1
         if (mt19.eq.2.and.mt.eq.18) iflag=1
      endif
      if (mtpi.eq.401) then
         if (mt.ge.102.and.mt.le.120) iflag=1
         if (ldis) iflag=1
         if (iverf.lt.6.and.mt.ge.700.and.mt.lt.800) iflag=1
         if (iverf.ge.6.and.mt.ge.600.and.mt.lt.850) iflag=1
      endif
      if (iverf.lt.6) then
         if (mtpi.eq.403.and.mt.ge.700.and.mt.le.719) iflag=1
         if (mtpi.eq.404.and.mt.ge.720.and.mt.le.739) iflag=1
         if (mtpi.eq.405.and.mt.ge.740.and.mt.le.759) iflag=1
         if (mtpi.eq.406.and.mt.ge.760.and.mt.le.779) iflag=1
         if (mtpi.eq.407.and.mt.ge.780.and.mt.le.799) iflag=1
      else
         if (mtpi.eq.403.and.mt.ge.600.and.mt.le.649) iflag=1
         if (mtpi.eq.404.and.mt.ge.650.and.mt.le.699) iflag=1
         if (mtpi.eq.405.and.mt.ge.700.and.mt.le.749) iflag=1
         if (mtpi.eq.406.and.mt.ge.750.and.mt.le.799) iflag=1
         if (mtpi.eq.407.and.mt.ge.800.and.mt.le.849) iflag=1
      endif
      if (mtpi.eq.mt+300) iflag=1
      if (iflag.eq.1) then
         nmt=nmt+1
         imt(nmt)=i
      endif
   enddo
   return
   end subroutine indx

   subroutine capdam(ee,dame,q,za,awr,mtd)
   !-------------------------------------------------------------------
   ! Compute damage energy for capture reactions.
   ! For (n,p),(n,d),(n,t),(n,3He),(n,a) the emitted particle gets
   ! ea=min(eavail,vc), vc with target Z,A (LANL method).
   ! Corrections:
   !  - ENDF-6 continuum mt649,699,749,799,849 are mapped to 103..107
   !    (they were all treated as (n,p)).
   !  - mt108-117 (several charged particles: (n,2a), (n,pa), ...) are
   !    computed with capmul (they were all treated as (n,p)).
   !  - the damage of the emitted charged particle itself is added
   !    (lab energy ea+bc+2*sqrt(ea*bc)*mu, bc=ax*e/(awr+1)**2), as
   !    sixbar does for the particles given in File 6.
   !  - mt103-107 (not split into levels, no File 4/6)
   !    whose residual has a mass number <= 4 (He-3(n,p)t, He-3(n,d),
   !    He-4(n,d)t, Li-6(n,t)a, ...) are two-body reactions to a single
   !    final state: exact two-body kinematics with the QI of File 3,
   !    isotropic in the centre of mass, 64-point Gauss rule, Lindhard
   !    partition of the residual and damage of the emitted particle
   !    (as disbar).  The barrier limit ea=min(eavail,vc) is a model of
   !    the continuum and does not apply there.  Other reactions keep the
   !    LANL model.
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   use endf   ! provides iverf,terp1
   use physics ! provides the light-particle mass ratios
   ! externals
   integer::mtd
   real(kr)::ee,dame,q,za,awr
   ! internals
   integer::iq,iz,mte,nnl,ncl,zcl(3),acl(3),ia
   logical::lmul,l2b
   real(kr)::e,zx,ax,denom,z,en,aw1fac
   real(kr)::awp2,thr2,afac2,arat2,r2,b2,g2,e2,u
   real(kr)::damn,daml,el,er,ea,ec,et,bc,ep,dum,epa
   real(kr)::ern,erl,erk
   real(kr),parameter::third=.333333333e0_kr
   real(kr),parameter::econ=1.029e6_kr
   real(kr),parameter::eps=1.e-10_kr
   real(kr),parameter::zero=0
   save en,damn,el,daml,ern,erl
   save zx,ax,denom,z,aw1fac,lmul,l2b,awp2,thr2,afac2,arat2

   !--initialize
   e=ee
   if (e.eq.zero) then
      ! ENDF-6 continuum levels are mapped to the parent reaction;
      ! without this mapping they were all treated as (n,p) (DLA, IAEA)
      mte=mtd
      if (iverf.ge.6.and.mtd.ge.600.and.mtd.le.849) mte=103+(mtd-600)/50
      ! reactions with several emitted particles (mt108-117, mt152-200,
      ! mt875-891): capmul.  Without this they were treated as (n,p).
      call mulpart(mtd,nnl,ncl,zcl,acl)
      lmul=(ncl.gt.0.or.nnl.ge.2)
      zx=0
      if (mte.gt.102) zx=1
      if (mte.eq.106.or.mte.eq.107) zx=2
      if (iverf.le.5.and.(mte.eq.778.or.mte.eq.798)) zx=2
      ax=0
      if (mte.gt.102) ax=1
      if (mte.eq.104) ax=2
      if (iverf.le.5.and.mte.eq.738) ax=2
      if (mte.eq.105.or.mte.eq.106) ax=3
      if (iverf.le.5.and.(mte.eq.758.or.mte.eq.778)) ax=3
      if (mte.eq.107) ax=4
      if (iverf.le.5.and.mte.eq.798) ax=4
      denom=1/awr**third
      if (ax.ne.zero) denom=1/(ax**third+awr**third)
      iz=nint(za/1000)
      z=iz
      ! two-body reactions to a single final state
      ! (DLA, IAEA, 5 Oct 2026)
      l2b=.false.
      ia=mod(nint(za),1000)
      if (.not.lmul.and.mtd.ge.103.and.mtd.le.107.and.ia.gt.0) then
         if (ia+1-nint(ax).le.4) l2b=.true.
      endif
      if (l2b) then
         if (mtd.eq.103) awp2=pnratio
         if (mtd.eq.104) awp2=dnratio
         if (mtd.eq.105) awp2=tnratio
         if (mtd.eq.106) awp2=hnratio
         if (mtd.eq.107) awp2=anratio
         thr2=((awr+1)/awr)*(-q)
         afac2=awp2/((awr+1)**2)
         arat2=awp2/(awr+1-awp2)
      endif
      en=0
      damn=df(en,z-zx,awr+1-ax,z,awr)
      ern=0
      dame=0
      aw1fac=1/(awr+1)
      return
   endif

   !--normal entry
   !--if energy not in current range,
   !--construct new interpolation range.
   if (ee.ge.en*(1-eps)) then
      el=en
      daml=damn
      erl=ern
      ! every energy is computed.  The damage and the mean recoil
      ! energy were computed at the ends of panels of 10 % (e=1.1*el)
      ! and interpolated lin-lin inside (panels inherited from LANL):
      ! up to 2.7 % in the kinematic limit of a charged-particle
      ! reaction where the Coulomb-barrier kink of the model falls in
      ! a panel (FENDL-3.2d N-14 (n,d) at 7.8 MeV), and the value at
      ! an energy depended on the energies asked before it (second
      ! pass of the common grid) (DLA, IAEA, 23 Dec 2026)
      e=ee
      dame=0
      erk=0
      if (mtd.eq.102) then
         ! capture followed by gamma emission
         er=e*aw1fac
         ea=awr*er+q
         er=er+ea*ea*rtm/2
         dame=df(er,z,awr+1,z,awr)
         erk=er
      else if (lmul) then
         ! emission of several charged particles (DLA, IAEA)
         call capmul(e,dame,q,za,awr,mtd)
         erk=erecm
      else if (l2b) then
         ! two-body reaction to a single final state:
         ! recoil e2=e*(1-2*g*u+g*g)*afac/arat, particle
         ! ep=e*(1+2*b*u+b*b)*afac, u=CM cosine of the particle
         ! (DLA, IAEA, Oct 2026)
         if (e.gt.thr2*(1+eps)) then
            r2=sqrt(1-thr2/e)
            b2=r2*sqrt(awr/arat2)
            g2=b2*arat2
            dum=df(zero,z-zx,awr+1-awp2,z,awr)
            do iq=1,64
               u=g64x(iq)
               e2=e*(1-2*g2*u+g2*g2)*afac2/arat2
               dame=dame+g64w(iq)*df(e2,z-zx,awr+1-awp2,z,awr)/2
               erk=erk+g64w(iq)*e2/2
            enddo
            dum=df(zero,zx,awp2,z,awr)
            do iq=1,64
               u=g64x(iq)
               ep=e*(1+2*b2*u+b2*b2)*afac2
               dame=dame+g64w(iq)*df(ep,zx,awp2,z,awr)/2
            enddo
            dum=df(zero,z-zx,awr+1-ax,z,awr)
         endif
      else if (ax.ne.zero) then
         ! capture followed by particle emission
         ea=q+awr*e*aw1fac
         if (ea.ge.zero) then
            et=(awr+1-ax)*e*aw1fac
            ec=econ*zx*z*denom
            if (ea.gt.ec*(1+eps)) ea=ec
            ! recoil of the residual nucleus (Lindhard constants are
            ! reset because the particle term below changes them) (DLA, IAEA)
            dum=df(zero,z-zx,awr+1-ax,z,awr)
            do iq=1,ng8
               er=(et-2*sqrt(et*ax*ea)*g8x(iq)+ax*ea)*aw1fac
               dame=dame+g8w(iq)*df(er,z-zx,awr+1-ax,z,awr)/2
               erk=erk+g8w(iq)*er/2
            enddo
            ! damage of the emitted charged particle itself, as done
            ! in sixbar for File 6 particles: lab energy
            ! ep=epa+bc+2*sqrt(epa*bc)*mu, bc=ax*e/(awr+1)**2
            ! epa=ea*(awr+1-ax)/(awr+1) is the cm energy of
            ! the particle when ea is the cm kinetic energy shared with
            ! the residual, as in the recoil term above (DLA, IAEA, Oct 2026)
            bc=ax*e*aw1fac*aw1fac
            epa=ea*(awr+1-ax)*aw1fac
            dum=df(zero,zx,ax,z,awr)
            do iq=1,ng8
               ep=epa+bc+2*sqrt(epa*bc)*g8x(iq)
               dame=dame+g8w(iq)*df(ep,zx,ax,z,awr)/2
            enddo
            dum=df(zero,z-zx,awr+1-ax,z,awr)
         endif
      endif
      en=e
      damn=dame
      ern=erk
   endif

   !--interpolate for damage energy
   call terp1(el,daml,en,damn,ee,dame,2)
   ! mean energy of the same products (kkerma=2 limit) (DLA, IAEA)
   if (mtd.ne.102) call terp1(el,erl,en,ern,ee,erecv,2)
   return
   end subroutine capdam

   real(kr) function evapmean(uu,ares)
   !-------------------------------------------------------------------
   ! Mean of the evaporation spectrum x*exp(-x/T) truncated at U=uu
   ! (energies in eV), with T=sqrt(U/a) and a=ares/8 1/MeV.  Used for
   ! the neutrons emitted in (n,nX) reactions (capmul).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   real(kr)::uu,ares
   real(kr)::tt,xu,ex
   real(kr),parameter::bigu=50.e0_kr
   real(kr),parameter::zero=0
   evapmean=0
   if (uu.le.zero.or.ares.le.zero) return
   tt=1.e6_kr*sqrt(1.e-6_kr*uu/(ares/8))
   xu=uu/tt
   if (xu.lt.1.e-3_kr) then
      evapmean=2*uu/3
   else if (xu.gt.bigu) then
      evapmean=2*tt
   else
      ex=exp(-xu)
      evapmean=tt*(2-ex*(xu*xu+2*xu+2))/(1-ex*(1+xu))
   endif
   return
   end function evapmean

   subroutine mulpart(mtd,nn,nc,zc,ac)
   !-------------------------------------------------------------------
   ! Number of neutrons nn and list of charged particles (zc,ac) for
   ! reactions with emission of several particles: (n,np), (n,na),
   ! ..., (n,2a), (n,pa), ..., the ENDF-6 reactions mt152-200 and the
   ! neutron-only reactions (n,2n), (n,3n), (n,4n), (n,xn), mt875-891.
   ! nn=nc=0 for reactions not in the list (single-particle emission,
   ! fission, capture, ...).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   integer::mtd,nn,nc,zc(3),ac(3)
   nn=0
   nc=0
   zc=0
   ac=0
   select case (mtd)
   case (11)   ! (n,2nd)
      nn=2; nc=1; zc(1)=1; ac(1)=2
   case (22)   ! (n,na)
      nn=1; nc=1; zc(1)=2; ac(1)=4
   case (23)   ! (n,n3a)
      nn=1; nc=3; zc(1:3)=2; ac(1:3)=4
   case (24)   ! (n,2na)
      nn=2; nc=1; zc(1)=2; ac(1)=4
   case (25)   ! (n,3na)
      nn=3; nc=1; zc(1)=2; ac(1)=4
   case (28)   ! (n,np)
      nn=1; nc=1; zc(1)=1; ac(1)=1
   case (29)   ! (n,n2a)
      nn=1; nc=2; zc(1:2)=2; ac(1:2)=4
   case (30)   ! (n,2n2a)
      nn=2; nc=2; zc(1:2)=2; ac(1:2)=4
   case (32)   ! (n,nd)
      nn=1; nc=1; zc(1)=1; ac(1)=2
   case (33)   ! (n,nt)
      nn=1; nc=1; zc(1)=1; ac(1)=3
   case (34)   ! (n,n3He)
      nn=1; nc=1; zc(1)=2; ac(1)=3
   case (35)   ! (n,nd2a)
      nn=1; nc=3; zc(1)=1; ac(1)=2; zc(2:3)=2; ac(2:3)=4
   case (36)   ! (n,nt2a)
      nn=1; nc=3; zc(1)=1; ac(1)=3; zc(2:3)=2; ac(2:3)=4
   case (41)   ! (n,2np)
      nn=2; nc=1; zc(1)=1; ac(1)=1
   case (42)   ! (n,3np)
      nn=3; nc=1; zc(1)=1; ac(1)=1
   case (44)   ! (n,n2p)
      nn=1; nc=2; zc(1:2)=1; ac(1:2)=1
   case (45)   ! (n,npa)
      nn=1; nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=4
   case (108)  ! (n,2a)
      nc=2; zc(1:2)=2; ac(1:2)=4
   case (109)  ! (n,3a)
      nc=3; zc(1:3)=2; ac(1:3)=4
   case (111)  ! (n,2p)
      nc=2; zc(1:2)=1; ac(1:2)=1
   case (112)  ! (n,pa)
      nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=4
   case (113)  ! (n,t2a)
      nc=3; zc(1)=1; ac(1)=3; zc(2:3)=2; ac(2:3)=4
   case (114)  ! (n,d2a)
      nc=3; zc(1)=1; ac(1)=2; zc(2:3)=2; ac(2:3)=4
   case (115)  ! (n,pd)
      nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=2
   case (116)  ! (n,pt)
      nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=3
   case (117)  ! (n,da)
      nc=2; zc(1)=1; ac(1)=2; zc(2)=2; ac(2)=4
   case (16)  ! (n,2n)
      nn=2
   case (17)  ! (n,3n)
      nn=3
   case (37)  ! (n,4n)
      nn=4
   case (152)  ! (n,5n)
      nn=5
   case (153)  ! (n,6n)
      nn=6
   case (154)  ! (n,2nt)
      nn=2; nc=1; zc(1)=1; ac(1)=3
   case (155)  ! (n,ta)
      nc=2; zc(1)=1; ac(1)=3; zc(2)=2; ac(2)=4
   case (156)  ! (n,4np)
      nn=4; nc=1; zc(1)=1; ac(1)=1
   case (157)  ! (n,3nd)
      nn=3; nc=1; zc(1)=1; ac(1)=2
   case (158)  ! (n,nda)
      nn=1; nc=2; zc(1)=1; ac(1)=2; zc(2)=2; ac(2)=4
   case (159)  ! (n,2npa)
      nn=2; nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=4
   case (160)  ! (n,7n)
      nn=7
   case (161)  ! (n,8n)
      nn=8
   case (162)  ! (n,5np)
      nn=5; nc=1; zc(1)=1; ac(1)=1
   case (163)  ! (n,6np)
      nn=6; nc=1; zc(1)=1; ac(1)=1
   case (164)  ! (n,7np)
      nn=7; nc=1; zc(1)=1; ac(1)=1
   case (165)  ! (n,4na)
      nn=4; nc=1; zc(1)=2; ac(1)=4
   case (166)  ! (n,5na)
      nn=5; nc=1; zc(1)=2; ac(1)=4
   case (167)  ! (n,6na)
      nn=6; nc=1; zc(1)=2; ac(1)=4
   case (168)  ! (n,7na)
      nn=7; nc=1; zc(1)=2; ac(1)=4
   case (169)  ! (n,4nd)
      nn=4; nc=1; zc(1)=1; ac(1)=2
   case (170)  ! (n,5nd)
      nn=5; nc=1; zc(1)=1; ac(1)=2
   case (171)  ! (n,6nd)
      nn=6; nc=1; zc(1)=1; ac(1)=2
   case (172)  ! (n,3nt)
      nn=3; nc=1; zc(1)=1; ac(1)=3
   case (173)  ! (n,4nt)
      nn=4; nc=1; zc(1)=1; ac(1)=3
   case (174)  ! (n,5nt)
      nn=5; nc=1; zc(1)=1; ac(1)=3
   case (175)  ! (n,6nt)
      nn=6; nc=1; zc(1)=1; ac(1)=3
   case (176)  ! (n,2n3He)
      nn=2; nc=1; zc(1)=2; ac(1)=3
   case (177)  ! (n,3n3He)
      nn=3; nc=1; zc(1)=2; ac(1)=3
   case (178)  ! (n,4n3He)
      nn=4; nc=1; zc(1)=2; ac(1)=3
   case (179)  ! (n,3n2p)
      nn=3; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1
   case (180)  ! (n,3n2a)
      nn=3; nc=2; zc(1)=2; ac(1)=4; zc(2)=2; ac(2)=4
   case (181)  ! (n,3npa)
      nn=3; nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=4
   case (182)  ! (n,dt)
      nc=2; zc(1)=1; ac(1)=2; zc(2)=1; ac(2)=3
   case (183)  ! (n,npd)
      nn=1; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=2
   case (184)  ! (n,npt)
      nn=1; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=3
   case (185)  ! (n,ndt)
      nn=1; nc=2; zc(1)=1; ac(1)=2; zc(2)=1; ac(2)=3
   case (186)  ! (n,np3He)
      nn=1; nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=3
   case (187)  ! (n,nd3He)
      nn=1; nc=2; zc(1)=1; ac(1)=2; zc(2)=2; ac(2)=3
   case (188)  ! (n,nt3He)
      nn=1; nc=2; zc(1)=1; ac(1)=3; zc(2)=2; ac(2)=3
   case (189)  ! (n,nta)
      nn=1; nc=2; zc(1)=1; ac(1)=3; zc(2)=2; ac(2)=4
   case (190)  ! (n,2n2p)
      nn=2; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1
   case (191)  ! (n,p3He)
      nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=3
   case (192)  ! (n,d3He)
      nc=2; zc(1)=1; ac(1)=2; zc(2)=2; ac(2)=3
   case (193)  ! (n,3Hea)
      nc=2; zc(1)=2; ac(1)=3; zc(2)=2; ac(2)=4
   case (194)  ! (n,4n2p)
      nn=4; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1
   case (195)  ! (n,4n2a)
      nn=4; nc=2; zc(1)=2; ac(1)=4; zc(2)=2; ac(2)=4
   case (196)  ! (n,4npa)
      nn=4; nc=2; zc(1)=1; ac(1)=1; zc(2)=2; ac(2)=4
   case (197)  ! (n,3p)
      nc=3; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1; zc(3)=1; ac(3)=1
   case (198)  ! (n,n3p)
      nn=1; nc=3; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1; zc(3)=1; ac(3)=1
   case (199)  ! (n,3n2pa)
      nn=3; nc=3; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1; zc(3)=2; ac(3)=4
   case (200)  ! (n,5n2p)
      nn=5; nc=2; zc(1)=1; ac(1)=1; zc(2)=1; ac(2)=1
   case (875:891)  ! (n,2n) to excited states
      nn=2
   end select
   return
   end subroutine mulpart

   subroutine capmul(ee,dame,q,za,awr,mtd,enf)
   !-------------------------------------------------------------------
   ! Damage energy for reactions emitting several particles without
   ! File 6: (n,np), (n,na), (n,2na), ... given with File 5 (conbar)
   ! and (n,2a), (n,pa), ... (mt108-117, capdam).  The available
   ! energy eavail=q+awr*e/(awr+1) is shared by sequential emission:
   ! first the neutrons, each with the mean of the evaporation
   ! spectrum x*exp(-x/T) on [0,U], T=sqrt(U/a), a=A/8 1/MeV; then the
   ! charged particles following the LANL method, each with
   ! min(vc,U/n), vc=1.029*z*Ze/(a**(1/3)+(Ae-1)**(1/3)) MeV for the
   ! emitting nucleus (Ze,Ae) and n the number of charged particles
   ! still to be emitted.  Each of these energies eps_i is the kinetic
   ! energy released in that emission, shared by the particle,
   ! eps_i*(M_i-m_i)/M_i, and the nucleus left (two-body, emitter of
   ! mass M_i), so that the products carry no more than eavail; for
   ! one charged particle and no neutron this is the capdam result
   ! (before 19 Dec 2026 eps_i was taken as the energy of the particle
   ! and the recoil was added on top) (DLA, IAEA, 19 Dec 2026).
   ! The kicks of the successive emissions are added incoherently
   ! (isotropic, uncorrelated): K=Ar*sum(eps_i*m_i/(M_i*(M_i-m_i))),
   ! er=B+K-2*sqrt(B*K)*mu, B=Ar*e/(awr+1)**2, averaged over mu with a
   ! 8-point Gauss rule; the Lindhard partition is computed for the
   ! true residual nucleus (Zr,Ar).  The damage of each emitted charged
   ! particle (lab energy epc+bc+2*sqrt(epc*bc)*mu, bc=a*e/(awr+1)**2,
   ! epc=eps*(M-m)/M) is added, as sixbar does for File 6 particles.
   ! Neutron-only reactions (nc=0,
   ! nn>1) without File 4/5/6 data are treated with the neutron part
   ! only.
   ! (DLA, IAEA)
   ! enf (optional, >= 0): mean laboratory energy per neutron given by
   ! the evaluation at this incident energy (File 5 spectrum, or the
   ! neutron subsection of File 6).  Each neutron then releases
   ! (enf-ee/(awr+1)**2)*M/(M-1) (its mean energy in the frame of the
   ! emitter, shared with the nucleus left), not above what is left,
   ! instead of the mean of the evaporation spectrum; the charged
   ! particles take min(vc,U/n) of what the neutrons of the file
   ! leave.  The evaporation mean was 0.5 to 1.2 MeV away from the
   ! neutron of the files: against a Monte Carlo of the emission with
   ! the neutron spectrum of the file the damage of (n,na) was 4 to 7 %
   ! off (FENDL-3.2d Mo-92 -6.6 %, Cd-110 +5.3 %), now 0.1 %.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd
   real(kr)::ee,dame,q,za,awr
   real(kr),intent(in),optional::enf
   ! internals
   integer::nn,nc,i,iq,zc(3),ac(3),ncp
   real(kr)::z,ea,u,ae,ze,ex,vc,sk,b,er,bc,ep,dum,epc(3)
   logical::lnf
   real(kr),parameter::third=.333333333e0_kr
   real(kr),parameter::econ=1.029e6_kr
   real(kr),parameter::zero=0
   dame=0
   erecm=0
   if (ee.eq.zero) return
   call mulpart(mtd,nn,nc,zc,ac)
   if (nc.eq.0.and.nn.lt.2) return
   z=nint(za/1000)
   ea=q+awr*ee/(awr+1)
   if (ea.le.zero) return
   u=ea
   ae=awr+1
   ze=z
   sk=0
   ! neutrons
   ! sk: sum of the squared velocity kicks of the nucleus left,
   ! eps*m/(M*(M-m)) (DLA, IAEA, 19 Dec 2026)
   ! neutron of the file (DLA, IAEA, 24 Dec 2026)
   lnf=.false.
   if (present(enf)) lnf=enf.ge.zero
   do i=1,nn
      if (ae-1.le.zero) return
      if (lnf) then
         ex=max(zero,enf-ee/((awr+1)*(awr+1)))*ae/(ae-1)
         if (ex.gt.u) ex=max(u,zero)
      else
         ex=evapmean(u,ae-1)
      endif
      sk=sk+ex/(ae*(ae-1))
      u=u-ex
      ae=ae-1
   enddo
   ! charged particles (LANL method)
   do i=1,nc
      if (ae-ac(i).le.zero) return
      vc=econ*zc(i)*ze/(ac(i)**third+(ae-1)**third)
      ex=min(vc,u/(nc-i+1))
      if (ex.lt.zero) ex=0
      ! energy of the particle and kick of the nucleus left
      ! (DLA, IAEA, 19 Dec 2026)
      epc(i)=ex*(ae-ac(i))/ae
      sk=sk+ac(i)*ex/(ae*(ae-ac(i)))
      u=u-ex
      ae=ae-ac(i)
      ze=ze-zc(i)
   enddo
   if (ae.lt.0.5_kr.or.ze.lt.0.5_kr) return
   sk=sk*ae
   b=ae*ee/((awr+1)*(awr+1))
   ! set the Lindhard constants for this residual nucleus
   er=df(zero,ze,ae,z,awr)
   do iq=1,ng8
      er=b+sk-2*sqrt(b*sk)*g8x(iq)
      dame=dame+g8w(iq)*df(er,ze,ae,z,awr)/2
      erecm=erecm+g8w(iq)*er/2
   enddo
   ! damage of each emitted charged particle itself (as in sixbar for
   ! File 6 particles): lab energy ep=ex+bc+2*sqrt(ex*bc)*mu with
   ! bc=a*e/(awr+1)**2, Lindhard partition of the particle in the target
   ncp=nc
   do i=1,ncp
      bc=ac(i)*ee/((awr+1)*(awr+1))
      dum=df(zero,real(zc(i),kr),real(ac(i),kr),z,awr)
      do iq=1,ng8
         ep=epc(i)+bc+2*sqrt(epc(i)*bc)*g8x(iq)
         dame=dame+g8w(iq)*df(ep,real(zc(i),kr),real(ac(i),kr),z,awr)/2
      enddo
   enddo
   ! restore the Lindhard constants of the residual nucleus
   if (ncp.gt.0) dum=df(zero,ze,ae,z,awr)
   return
   end subroutine capmul

   subroutine cpkset(mtd,za,awr,q)
   !-------------------------------------------------------------------
   ! Charged particles of reaction mtd that the evaluation does not
   ! describe (mulpart), emitted after its nncp neutrons, for cpkdam:
   ! emitter (charge of the target, mass aecp=awr+1-nncp), Q value and
   ! the constants of the damage function (dfcon) of the true residual
   ! (1) and of each particle (2,...) in the lattice of the target.
   ! ncpk=0 if the reaction emits no charged particle or leaves no
   ! nucleus.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd
   real(kr)::za,awr,q
   ! internals
   integer::nn,nc,i,zc(3),ac(3)
   real(kr)::z,zf,af
   ncpk=0
   nncp=0
   qcpk=q
   z=nint(za/1000)
   call mulpart(mtd,nn,nc,zc,ac)
   if (nc.le.0) return
   zecp=z
   aecp=awr+1-nn
   zf=z
   af=aecp
   do i=1,nc
      zcpk(i)=zc(i)
      acpk(i)=ac(i)
      zf=zf-zc(i)
      af=af-ac(i)
   enddo
   if (af.lt.0.5_kr.or.zf.lt.0.5_kr) return
   call dfcon(zf,af,z,awr,rlcp(1),flcp(1))
   do i=1,nc
      call dfcon(zcpk(i),acpk(i),z,awr,rlcp(i+1),flcp(i+1))
   enddo
   nncp=nn
   ncpk=nc
   return
   end subroutine cpkset

   real(kr) function cpkdam(er0,u0)
   !-------------------------------------------------------------------
   ! Mean damage energy after the emission of the charged particles of
   ! cpkset from a nucleus (the emitter: target charge, mass aecp)
   ! that moves with laboratory energy er0 and has the energy u0 left:
   ! damage of the true residual and of each particle.  The particles
   ! as in capmul (LANL method): particle i releases
   ! ex=min(vc,u/(n-i+1)), shared with the nucleus left; the kicks are
   ! added in quadrature and the direction of the total kick is
   ! isotropic in the frame of the emitter (exact for one particle):
   !    er = b + s - 2 sqrt(b s) mu,  b = (Ares/aecp) er0,
   !    ep = epc + bc + 2 sqrt(epc bc) mu,  bc = (ac/aecp) er0,
   ! integrated over mu with the 8-point Gauss rule of the module.
   ! With er0=e/(awr+1), u0=q+awr*e/(awr+1) and no neutron it is capmul.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::er0,u0
   ! internals
   integer::i,iq
   real(kr)::ae,ze,u,ex,vc,sk,b,c,bc,e1,s,epc(3)
   real(kr),parameter::third=.333333333e0_kr
   real(kr),parameter::econ=1.029e6_kr
   real(kr),parameter::zero=0
   cpkdam=0
   if (ncpk.le.0) return
   e1=er0
   if (e1.lt.zero) e1=0
   u=u0
   if (u.lt.zero) u=0
   ae=aecp
   ze=zecp
   sk=0
   do i=1,ncpk
      vc=econ*zcpk(i)*ze/(acpk(i)**third+(ae-1)**third)
      ex=min(vc,u/(ncpk-i+1))
      if (ex.lt.zero) ex=0
      epc(i)=ex*(ae-acpk(i))/ae
      sk=sk+acpk(i)*ex/(ae*(ae-acpk(i)))
      u=u-ex
      ae=ae-acpk(i)
      ze=ze-zcpk(i)
   enddo
   sk=sk*ae
   b=ae*e1/aecp
   c=2*sqrt(b*sk)
   s=0
   do iq=1,ng8
      s=s+g8w(iq)*dflc(b+sk-c*g8x(iq),rlcp(1),flcp(1))/2
   enddo
   do i=1,ncpk
      bc=acpk(i)*e1/aecp
      c=2*sqrt(epc(i)*bc)
      do iq=1,ng8
         s=s+g8w(iq)*dflc(epc(i)+bc+c*g8x(iq),rlcp(i+1),flcp(i+1))/2
      enddo
   enddo
   cpkdam=s
   return
   end function cpkdam

   subroutine dfcon(zr,ar,zl,al,rl,f)
   !-------------------------------------------------------------------
   ! Constants of the damage function df (Lindhard partition) of an
   ! ion (zr,ar) in the lattice (zl,al), for dflc: the expressions of
   ! df, kept by the caller so that several ions can be alternated
   ! without setting them again.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::zr,ar,zl,al,rl,f
   real(kr)::el,denom
   real(kr),parameter::twothd=.666666667e0_kr
   real(kr),parameter::threeq=.75e0_kr
   real(kr),parameter::onep5=1.5e0_kr
   real(kr),parameter::c1=30.724e0_kr
   real(kr),parameter::c2=.0793e0_kr
   el=c1*zr*zl*sqrt(zr**twothd+zl**twothd)*(ar+al)/al
   rl=1/el
   denom=(zr**twothd+zl**twothd)**threeq*ar**onep5*sqrt(al)
   f=c2*zr**twothd*sqrt(zl)*(ar+al)**onep5/denom
   return
   end subroutine dfcon

   real(kr) function dflc(e,rl,f)
   !-------------------------------------------------------------------
   ! Damage function df with the constants of dfcon.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::e,rl,f
   real(kr)::ep,esq
   real(kr),parameter::sixth=.166666667e0_kr
   real(kr),parameter::c3=3.4008e0_kr
   real(kr),parameter::c4=.40244e0_kr
   real(kr),parameter::zero=0
   dflc=0
   if (e.le.zero.or.e.lt.break) return
   ep=e*rl
   esq=sqrt(ep)
   dflc=e/(1+f*(c3*exp(sixth*log(ep))+c4*esq*sqrt(esq)+ep))
   return
   end function dflc

   subroutine disbar(ee,ebar,dame,q,za,awr,ntape,matd,mtd,a,nwa)
   !-------------------------------------------------------------------
   ! Compute ebar and damage energy for discrete scattering.
   ! For discrete charged-particle levels (File 4 only) the damage of
   ! the emitted particle is added to the recoil damage, as sixbar does
   ! for the particles given in File 6.
   ! for discrete charged-particle levels the Lindhard
   ! partition of the recoil uses the residual nucleus, zr=z-zp and
   ! ar=awr+1-awp (the LANL code used the target z and awr), as capdam
   ! does for the continuum; the kinematics already used the residual
   ! mass.  The File 4 distribution is used as given in the angular
   ! integrations (no clipping of negative values, as in tabdmn).
   ! (DLA, IAEA, 5 Oct 2026)
   ! ebar and the damage are computed at every incident energy.  They
   ! were computed at the ends of panels of 10 per cent in energy (or
   ! the next File 4 energy) and interpolated lin-lin inside: exact
   ! for elastic scattering, but for the levels ebar/e goes as
   ! 1-thresh/e, so the heating was always too high (Fe-56 mt301
   ! +2.5 per cent at 1.14 MeV), and the damage started from zero
   ! over a whole panel at its onset.  (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides iverf,terp1
   use mathm ! provides legndr,legfit,legtlt
   use physics !get global physics and light particle mass constants
   use util ! provides mess
   ! externals
   integer::ntape,matd,mtd,nwa
   real(kr)::ee,ebar,dame,q,za,awr,a(*)
   ! internals
   integer::imiss,i,mfd,nld,lcd,idis,iz,iq,il
   real(kr)::e,thresh,awp,afact,arat,en,cn,el,cl,z
   real(kr)::daml,damn,enx,enext,u,f,e2,ce,r,b,g,test,wbar
   integer::lwmx
   character(60)::strng
   real(kr),parameter::wmax=0.999999e0_kr
   real(kr)::fl(65),p(65),zpd,ep,dum,zr,ar
   real(kr)::erl,ern,erk,ebk,ub,hb
   real(kr),parameter::ubmax=0.99e0_kr
   integer,parameter::nq=64
   real(kr),dimension(64),parameter::qp=(/&
     -9.99305042E-01_kr,-9.96340117E-01_kr,-9.91013371E-01_kr,&
     -9.83336254E-01_kr,-9.73326828E-01_kr,-9.61008800E-01_kr,&
     -9.46411375E-01_kr,-9.29569172E-01_kr,-9.10522137E-01_kr,&
     -8.89315446E-01_kr,-8.65999398E-01_kr,-8.40629296E-01_kr,&
     -8.13265315E-01_kr,-7.83972359E-01_kr,-7.52819907E-01_kr,&
     -7.19881850E-01_kr,-6.85236313E-01_kr,-6.48965471E-01_kr,&
     -6.11155355E-01_kr,-5.71895646E-01_kr,-5.31279464E-01_kr,&
     -4.89403146E-01_kr,-4.46366017E-01_kr,-4.02270158E-01_kr,&
     -3.57220158E-01_kr,-3.11322872E-01_kr,-2.64687162E-01_kr,&
     -2.17423644E-01_kr,-1.69644420E-01_kr,-1.21462819E-01_kr,&
     -7.29931218E-02_kr,-2.43502927E-02_kr, 2.43502927E-02_kr,&
      7.29931218E-02_kr, 1.21462819E-01_kr, 1.69644420E-01_kr,&
      2.17423644E-01_kr, 2.64687162E-01_kr, 3.11322872E-01_kr,&
      3.57220158E-01_kr, 4.02270158E-01_kr, 4.46366017E-01_kr,&
      4.89403146E-01_kr, 5.31279464E-01_kr, 5.71895646E-01_kr,&
      6.11155355E-01_kr, 6.48965471E-01_kr, 6.85236313E-01_kr,&
      7.19881850E-01_kr, 7.52819907E-01_kr, 7.83972359E-01_kr,&
      8.13265315E-01_kr, 8.40629296E-01_kr, 8.65999398E-01_kr,&
      8.89315446E-01_kr, 9.10522137E-01_kr, 9.29569172E-01_kr,&
      9.46411375E-01_kr, 9.61008800E-01_kr, 9.73326828E-01_kr,&
      9.83336254E-01_kr, 9.91013371E-01_kr, 9.96340117E-01_kr,&
      9.99305042E-01_kr/)
   real(kr),dimension(64),parameter::qw=(/&
      1.78328072E-03_kr, 4.14703326E-03_kr, 6.50445797E-03_kr,&
      8.84675983E-03_kr, 1.11681395E-02_kr, 1.34630479E-02_kr,&
      1.57260305E-02_kr, 1.79517158E-02_kr, 2.01348232E-02_kr,&
      2.22701738E-02_kr, 2.43527026E-02_kr, 2.63774697E-02_kr,&
      2.83396726E-02_kr, 3.02346571E-02_kr, 3.20579284E-02_kr,&
      3.38051618E-02_kr, 3.54722133E-02_kr, 3.70551285E-02_kr,&
      3.85501532E-02_kr, 3.99537411E-02_kr, 4.12625632E-02_kr,&
      4.24735151E-02_kr, 4.35837245E-02_kr, 4.45905582E-02_kr,&
      4.54916279E-02_kr, 4.62847966E-02_kr, 4.69681828E-02_kr,&
      4.75401657E-02_kr, 4.79993886E-02_kr, 4.83447622E-02_kr,&
      4.85754674E-02_kr, 4.86909570E-02_kr, 4.86909570E-02_kr,&
      4.85754674E-02_kr, 4.83447622E-02_kr, 4.79993886E-02_kr,&
      4.75401657E-02_kr, 4.69681828E-02_kr, 4.62847966E-02_kr,&
      4.54916279E-02_kr, 4.45905582E-02_kr, 4.35837245E-02_kr,&
      4.24735151E-02_kr, 4.12625632E-02_kr, 3.99537411E-02_kr,&
      3.85501532E-02_kr, 3.70551285E-02_kr, 3.54722133E-02_kr,&
      3.38051618E-02_kr, 3.20579284E-02_kr, 3.02346571E-02_kr,&
      2.83396726E-02_kr, 2.63774697E-02_kr, 2.43527026E-02_kr,&
      2.22701738E-02_kr, 2.01348232E-02_kr, 1.79517158E-02_kr,&
      1.57260305E-02_kr, 1.34630479E-02_kr, 1.11681395E-02_kr,&
      8.84675983E-03_kr, 6.50445797E-03_kr, 4.14703326E-03_kr,&
      1.78328072E-03_kr/)
   real(kr),parameter::edis=25.e0_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   save imiss,thresh,awp,afact,arat
   save en,cn,el,cl,z,daml,damn,enx,enext,zpd,zr,ar
   save lwmx,erl,ern,ebk
   ! negative values of the expansion (DLA, IAEA, 20 Dec 2026)
   integer::kept,nx
   real(kr)::tl(5),area,fd,xn(nqn),wn(nqn)

   !--initialize if e=0.
   e=ee
   if (e.eq.zero) then
      lwmx=0
      imiss=0
      do i=1,nmiss4
         if (miss4(i).eq.mtd) imiss=1
      enddo
      if (imiss.ne.1) then
         mfd=4
         nld=60
         lcd=2
         call hgtfle(e,enext,idis,fl,nld,lcd,matd,mfd,mtd,&
           ntape,a,nwa)
      else
         nld=1
         enext=etop
      endif
      thresh=((awr+1)/awr)*(-q)
      awp=1
      if (iverf.le.5.and.mtd.ge.700.and.mtd.lt.718) awp=pnratio
      if (iverf.le.5.and.mtd.ge.720.and.mtd.lt.738) awp=dnratio
      if (iverf.le.5.and.mtd.ge.740.and.mtd.lt.758) awp=tnratio
      if (iverf.le.5.and.mtd.ge.760.and.mtd.lt.778) awp=hnratio
      if (iverf.le.5.and.mtd.ge.780.and.mtd.lt.798) awp=anratio
      if (iverf.ge.6.and.mtd.ge.600.and.mtd.lt.649) awp=pnratio
      if (iverf.ge.6.and.mtd.ge.650.and.mtd.lt.699) awp=dnratio
      if (iverf.ge.6.and.mtd.ge.700.and.mtd.lt.749) awp=tnratio
      if (iverf.ge.6.and.mtd.ge.750.and.mtd.lt.799) awp=hnratio
      if (iverf.ge.6.and.mtd.ge.800.and.mtd.lt.849) awp=anratio
      afact=awp/((awr+1)**2)
      arat=awp/(awr+1-awp)
      ! charge of the emitted particle (discrete charged-particle levels)
      ! (DLA, IAEA)
      zpd=0
      if (iverf.le.5.and.mtd.ge.700.and.mtd.lt.758) zpd=1
      if (iverf.le.5.and.mtd.ge.760.and.mtd.lt.798) zpd=2
      if (iverf.ge.6.and.mtd.ge.600.and.mtd.lt.749) zpd=1
      if (iverf.ge.6.and.mtd.ge.750.and.mtd.lt.849) zpd=2
      en=0
      cn=0
      el=0
      cl=0
      enx=0
      if (idame.ne.0) then
         iz=nint(za/1000)
         z=iz
         ! recoil nucleus: target for neutron levels, residual
         ! (z-zp, awr+1-awp) for charged-particle levels (DLA, IAEA)
         zr=z
         ar=awr
         if (zpd.gt.zero) then
            zr=z-zpd
            ar=awr+1-awp
         endif
         ! the residual breaks up (flag LR): its fragments, which
         ! share qm-qi in its rest frame (DLA, IAEA, 18 Dec 2026)
         call brkset(lrbk,mtd,zr,ar)
         ebk=qmbk-qibk
         if (ebk.lt.zero) ebk=0
         damn=df(e,zr,ar,z,awr)
         daml=damn
         ern=0
         erl=0
         if (mtd.eq.2) then
            daml=0
            enx=edis*arat/(4*afact)
            damn=0
         endif
      endif
      return
   endif

   !--normal entry.
   if (ee.le.en*(1+small)) go to 130
   el=en
   cl=cn
   if (idame.ne.0) daml=damn
   if (idame.ne.0) erl=ern
   ! every energy is computed (DLA, IAEA, 18 Dec 2026)
   e=ee
   r=1
   if (mtd.ne.2) then
      if (thresh.ge.e*(1-small)) then
         r=0
      else
         r=sqrt(1-thresh/e)
      endif
   endif
   if (imiss.ne.1) then
      mfd=4
      nld=60
      lcd=2
      call hgtfle(e,enext,idis,fl,nld,lcd,matd,mfd,mtd,ntape,a,nwa)
   else
      nld=1
      fl(1)=1
      fl(2)=0
   endif
   en=e
   b=r*sqrt(awr/arat)
   g=b*arat
   cn=0
   test=1
   test=test/1000000
   ! mean laboratory energy of the charged particle of a level, from
   ! the mean cosine of the file; ebar stays zero for it (deposited
   ! locally).  Only a test quantity of the selection of nodes of
   ! the common grid.  (DLA, IAEA, 23 Dec 2026)
   ecpl=0
   if (abs(awp-1).gt.test) ecpl=e*(1+2*b*fl(2)+b*b)*afact
   if (abs(awp-1).gt.test) go to 120

   !--compute ebar
   wbar=fl(2)
   ! mean cosine limited to 1-1e-6 (was qp(64)=0.999305, which cut
   ! forward-peaked distributions); message once per mt
   ! (DLA, IAEA, 20 Oct 2026)
   if (wbar.gt.wmax) then
      wbar=wmax
      if (lwmx.eq.0) then
         write(strng,'(''mt'',i4,'' mean cosine limited to 0.999999'',&
           &'' at'',1p,e10.3,'' ev'')') mtd,e
         call mess('disbar',strng,' ')
         lwmx=1
      endif
   endif
   cn=(1+2*b*wbar+b*b)*afact
   if (idame.eq.0) go to 130
   if (e.lt.enx*(1-small)) go to 130

   !--angle integration by gauss-legendre method.
  120 continue
   dame=0
   erk=0
   ! charged-particle levels come here also without damage option (DLA, IAEA)
   if (idame.eq.0) go to 130
   dum=df(zero,zr,ar,z,awr)
   ! the damage function is zero below break and steps to about
   ! 0.8 break there; the fixed rule on (-1,1) does not see the step
   ! (elastic damage per reaction off by 4-11 per cent just above
   ! its onset, 1.5 per cent up to ten times the onset).  The recoil
   ! energy e2 decreases with u: near the onset (ub < ubmax) the
   ! damage is integrated with the same rule on (-1,ub), where e2
   ! is not below break (hb = half the range).  Not for a residual
   ! that breaks up.  (DLA, IAEA, 21 Dec 2026)
   hb=1
   if (nbk.eq.0.and.g.gt.zero) then
      ub=(1+g*g-break*arat/(e*afact))/(2*g)
      if (ub.lt.ubmax) hb=(ub+1)/2
      if (hb.lt.zero) hb=0
   endif
   ! an expansion that becomes negative: the damage is that of the
   ! distribution without negative values that keeps its norm, mean
   ! cosine and second moment (the rule of groupr and acer); the
   ! energies depend on the mean cosine only and do not change
   ! (DLA, IAEA, 20 Dec 2026)
   kept=-1
   nx=nq
   xn(1:nq)=qp
   wn(1:nq)=qw
   if (lnegfl.and.imiss.ne.1) then
      call legfit(fl,nld,tl,kept,area)
      if (kept.ge.0) then
         nx=nqn
         xn=xqn
         wn=wqn
      endif
   endif
   do iq=1,nx
      u=xn(iq)
      if (hb.lt.1) u=-1+hb*(xn(iq)+1)
      call legndr(u,p,nld)
      f=0
      do il=1,nld
         f=f+(2*il-1)*fl(il)*p(il)/2
      enddo
      fd=f
      if (kept.ge.0) fd=legtlt(f,u,tl)
      if (kept.eq.0) f=fd
      e2=e*(1-2*g*u+g*g)*afact/arat
      if (hb.lt.1.and.e2.lt.break) e2=break
      ! damage of the fragments when the residual breaks up (the
      ! damage of the unbroken residual was taken: with the levels
      ! of Li-6, Li-7, B-10, C-12 the damage was 40 to 60 per cent
      ! too high) (DLA, IAEA, 18 Dec 2026)
      if (nbk.gt.0) then
         dame=dame+wn(iq)*fd*brkdam(e2,ebk,z,awr)
      else
         dame=dame+hb*wn(iq)*fd*df(e2,zr,ar,z,awr)
      endif
      erk=erk+wn(iq)*f*e2
   enddo
   ! mean recoil energy over all the cosines (not used for elastic)
   if (hb.lt.1.and.mtd.ne.2) then
      erk=0
      do iq=1,nq
         u=qp(iq)
         call legndr(u,p,nld)
         f=0
         do il=1,nld
            f=f+(2*il-1)*fl(il)*p(il)/2
         enddo
         erk=erk+qw(iq)*f*e*(1-2*g*u+g*g)*afact/arat
      enddo
   endif
   ! damage of the emitted charged particle itself (as in sixbar for
   ! File 6 particles): lab energy ep=e*afact*(1+2*b*u+b*b) (DLA, IAEA)
   if (zpd.gt.zero.and.r.gt.zero) then
      dum=df(zero,zpd,awp,z,awr)
      do iq=1,nx
         u=xn(iq)
         call legndr(u,p,nld)
         f=0
         do il=1,nld
            f=f+(2*il-1)*fl(il)*p(il)/2
         enddo
         if (kept.ge.0) f=legtlt(f,u,tl)
         ep=e*(1+2*b*u+b*b)*afact
         dame=dame+wn(iq)*f*df(ep,zpd,awp,z,awr)
      enddo
      ! restore the Lindhard constants of the recoil nucleus (DLA, IAEA)
      dum=df(zero,zr,ar,z,awr)
   endif
   if (dame.lt.zero) dame=zero
   damn=dame
   if (erk.lt.zero) erk=zero
   ern=erk

   !--results (ee=en here, except for a repeated or lower energy).
  130 continue
   call terp1(el,cl,en,cn,ee,ce,2)
   ebar=ee*ce
   if (idame.gt.0) then
      call terp1(el,daml,en,damn,ee,dame,2)
      ! mean energy of the same products (kkerma=2 limit) (DLA, IAEA)
      if (mtd.ne.2.and.ee.ge.enx*(1-small)) call terp1(el,erl,en,ern,ee,erecv,2)
   endif
   return
   end subroutine disbar

   real(kr) function df(e,zr,ar,zl,al)
   !-------------------------------------------------------------------
   ! Damage function using the Lindhard partition of
   ! energy between atomic and electronic motion.
   ! Call with e=0 for each reaction to precompute the constants.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e,zr,ar,zl,al
   ! internals
   real(kr)::el,rel,denom,fl,ep,dam,esq
   real(kr),parameter::twothd=.666666667e0_kr
   real(kr),parameter::threeq=.75e0_kr
   real(kr),parameter::sixth=.166666667e0_kr
   real(kr),parameter::onep5=1.5e0_kr
   real(kr),parameter::c1=30.724e0_kr
   real(kr),parameter::c2=.0793e0_kr
   real(kr),parameter::c3=3.4008e0_kr
   real(kr),parameter::c4=.40244e0_kr
   real(kr),parameter::zero=0
   save rel,fl

   if (zr.eq.zero) then
      df=0
   else if (e.le.zero) then
      el=c1*zr*zl*sqrt(zr**twothd+zl**twothd)*(ar+al)/al
      rel=1/el
      denom=(zr**twothd+zl**twothd)**threeq*ar**onep5*sqrt(al)
      fl=c2*zr**twothd*sqrt(zl)*(ar+al)**onep5/denom
      df=0
   else if (e.lt.break) then
      df=0
   else
      ep=e*rel
      ! the two powers with a logarithm, an exponential and two square
      ! roots (same value within round-off; they took most of the time of the damage of the
      ! recoil spectra of File 6) (DLA, IAEA, 23 Dec 2026)
      esq=sqrt(ep)
      dam=e/(1+fl*(c3*exp(sixth*log(ep))+c4*esq*sqrt(esq)+ep))
      df=dam
   endif
   return
   end function df

   subroutine brkset(lr,mtd,zr,ar)
   !-------------------------------------------------------------------
   ! Fragments of a residual nucleus (charge zr, mass ar in neutron
   ! masses) that breaks up as the flag LR of File 3 says, i.e. the
   ! particles emitted after the first one,
   !    22 a      23 3a     24 n a    25 2n a   28 p      29 2a
   !    30 n 2a   32 d      33 t      34 3He    35 d 2a   36 t 2a
   ! and the nucleus left, if any (charge and mass by difference).
   ! They are stored in zbk, abk (nbk fragments).  nbk=0, no break-up,
   ! for the other values of LR (0; 31, 39, 40: photons, internal
   ! conversion, pair formation) and when the residual cannot give
   ! these particles (message).
   ! QM=0 with a break-up flag (the energy of the break-up is missing
   ! in the file; the heating balance uses the same QM): message, once
   ! per run of heatr.
   ! (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   use physics ! light particle masses
   use util ! provides mess
   ! externals
   integer::lr,mtd
   real(kr)::zr,ar
   ! internals
   integer::i,np,kp(3)
   real(kr)::zs,as,zpt(6),apt(6)
   character(60)::strng
   real(kr),parameter::zero=0
   real(kr),parameter::half=0.5e0_kr

   nbk=0
   !--particles: 1 n, 2 p, 3 d, 4 t, 5 3He, 6 alpha
   zpt=(/0,1,1,1,2,2/)
   apt(1)=1
   apt(2)=pnratio
   apt(3)=dnratio
   apt(4)=tnratio
   apt(5)=hnratio
   apt(6)=anratio
   np=0
   kp=6
   select case (lr)
   case (22)
      np=1
   case (23)
      np=3
   case (24)
      np=2
      kp(1)=1
   case (25)
      np=3
      kp(1)=1
      kp(2)=1
   case (28)
      np=1
      kp(1)=2
   case (29)
      np=2
   case (30)
      np=3
      kp(1)=1
   case (32)
      np=1
      kp(1)=3
   case (33)
      np=1
      kp(1)=4
   case (34)
      np=1
      kp(1)=5
   case (35)
      np=3
      kp(1)=3
   case (36)
      np=3
      kp(1)=4
   case default
      return
   end select
   zs=zr
   as=ar
   do i=1,np
      nbk=nbk+1
      zbk(nbk)=zpt(kp(i))
      abk(nbk)=apt(kp(i))
      zs=zs-zbk(nbk)
      as=as-abk(nbk)
   enddo
   if (zs.lt.-half.or.as.lt.-half) then
      write(strng,'(''mt'',i3,'' lr='',i2,'': the residual cannot give'',&
        &'' these particles'')') mtd,lr
      call mess('brkset',strng,'damage of the unbroken residual')
      nbk=0
      return
   endif
   !--nucleus left
   if (as.gt.half) then
      nbk=nbk+1
      zbk(nbk)=zs
      if (zs.lt.half) zbk(nbk)=0
      abk(nbk)=as
   endif
   if (nbk.lt.2) nbk=0
   if (nbk.gt.0.and.qmbk.eq.zero.and.ibkm.eq.0) then
      write(strng,'(''mt'',i3,'' lr='',i2,'': break-up flag with qm=0'')')&
        mtd,lr
      call mess('brkset',strng,&
        'break-up energy missing in qm; fragments share e-ep-er')
      ibkm=1
   endif
   return
   end subroutine brkset

   real(kr) function brkdam(er,eb,zl,al)
   !-------------------------------------------------------------------
   ! Mean damage energy of the fragments (brkset) of a residual
   ! nucleus with laboratory kinetic energy er that breaks up; the
   ! fragments share the energy eb in its rest frame, isotropically.
   ! Two fragments: fragment i (mass m of the total M) has
   !    e = (m/M) er + ep + 2 u sqrt((m/M) er ep),  ep = eb (M-m)/M,
   ! with u, the cosine of the decay angle, uniform in (-1,1): the
   ! damage function is integrated over u with the 8-point Gauss rule
   ! of the module, the range divided where e crosses the displacement
   ! energy (step of the damage function).
   ! Three or more fragments: each with its mean energy,
   !    e = (m/M) er + eb (1-m/M)/(n-1)   (n-body phase space).
   ! The Lindhard constants of df are those of the last fragment on
   ! return: the caller must set them again before using df.
   ! (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::er,eb,zl,al
   ! internals
   integer::i,iq,ks,ns
   real(kr)::am,e1,e0,a,ep,c,us,ua,ub,u,s,dum
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   brkdam=0
   if (nbk.lt.2) return
   am=0
   do i=1,nbk
      am=am+abk(i)
   enddo
   e1=er
   if (e1.lt.zero) e1=0
   e0=eb
   if (e0.lt.zero) e0=0
   do i=1,nbk
      if (zbk(i).gt.zero) then
         dum=df(zero,zbk(i),abk(i),zl,al)
         a=abk(i)/am*e1
         if (nbk.eq.2) then
            ep=e0*(am-abk(i))/am
            c=2*sqrt(a*ep)
            ns=1
            us=0
            if (c.gt.zero) then
               us=(break-a-ep)/c
               if (us.gt.-one.and.us.lt.one) ns=2
            endif
            s=0
            do ks=1,ns
               ua=-1
               ub=1
               if (ns.eq.2.and.ks.eq.1) ub=us
               if (ns.eq.2.and.ks.eq.2) ua=us
               do iq=1,ng8
                  u=(ua+ub)/2+(ub-ua)/2*g8x(iq)
                  s=s+g8w(iq)*(ub-ua)/4*df(a+ep+c*u,zbk(i),abk(i),zl,al)
               enddo
            enddo
            brkdam=brkdam+s
         else
            ep=e0*(am-abk(i))/am/(nbk-1)
            brkdam=brkdam+df(a+ep,zbk(i),abk(i),zl,al)
         endif
      endif
   enddo
   return
   end function brkdam

   real(kr) function erinv(d,zr,ar,zl,al)
   !-------------------------------------------------------------------
   ! Recoil energy whose Lindhard damage energy is d (inverse of df,
   ! same constants, computed here without changing the saved state of
   ! df).  For one recoil species, D concave: erinv(<D>) <= <E>.
   ! (DLA, IAEA, 2 Nov 2026)
   !-------------------------------------------------------------------
   real(kr)::d,zr,ar,zl,al
   integer::it
   real(kr)::el,rel,fl,denom,elo,ehi,em,dm
   real(kr),parameter::twothd=.666666667e0_kr
   real(kr),parameter::threeq=.75e0_kr
   real(kr),parameter::sixth=.166666667e0_kr
   real(kr),parameter::onep5=1.5e0_kr
   real(kr),parameter::c1=30.724e0_kr
   real(kr),parameter::c2=.0793e0_kr
   real(kr),parameter::c3=3.4008e0_kr
   real(kr),parameter::c4=.40244e0_kr
   real(kr),parameter::zero=0
   erinv=d
   if (d.le.zero.or.zr.eq.zero) return
   el=c1*zr*zl*sqrt(zr**twothd+zl**twothd)*(ar+al)/al
   rel=1/el
   denom=(zr**twothd+zl**twothd)**threeq*ar**onep5*sqrt(al)
   fl=c2*zr**twothd*sqrt(zl)*(ar+al)**onep5/denom
   elo=d
   ehi=2*d
   do it=1,200
      dm=ehi/(1+fl*(c3*(ehi*rel)**sixth+c4*(ehi*rel)**threeq+ehi*rel))
      if (dm.ge.d) exit
      elo=ehi
      ehi=2*ehi
   enddo
   do it=1,100
      em=(elo+ehi)/2
      dm=em/(1+fl*(c3*(em*rel)**sixth+c4*(em*rel)**threeq+em*rel))
      if (dm.lt.d) then
         elo=em
      else
         ehi=em
      endif
      if (ehi-elo.le.1.e-10_kr*ehi) exit
   enddo
   erinv=(elo+ehi)/2
   return
   end function erinv

   subroutine conbar(e,ebar,dame,nin,nscr,matd,mtd,&
     c,ncmax,b,nbmax,yld,q)
   !-------------------------------------------------------------------
   ! Calculate neutron ebar and damage energy
   ! for continuum scattering reactions.
   ! Damage: reactions with charged particles ((n,np), (n,na), ...)
   ! use capmul; neutron-only reactions use tabdmn/anadmn with the
   ! evaluated neutron spectrum and the momentum of all nu emitted
   ! neutrons; fission: recoil of the fissioning nucleus from one
   ! neutron (tabdmn).  anadam and tabdam removed (DLA, IAEA, 22 Dec 2026).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   use util ! provides error
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,nscr,matd,mtd,ncmax,nbmax
   real(kr)::e,ebar,dame,c(ncmax),b(nbmax),yld,q
   ! internals
   integer::l,mf1,mt1,mfd,idis,nb,nw,iz,il,ik,nktot
   integer::ip,ir,idisc,nr,np,ll,nnr,inn,ie,idone,ii,mtt
   integer::lf,nne,lnow,iraw,ne,nnm,ncm,zcm(3),acm(3),nun,iout
   logical::lrp5
   logical::lfis,lbk91
   character(60)::strng
   real(kr)::enext,t1,t2,ehi,fhi,dhi,pe,eihi,etp,f,d,s
   integer::jr1,jr2,jj,intf5
   logical::lub5
   real(kr)::w5,ya0,ya1,yb0,yb1,yx0,yx1
   real(kr),dimension(:),allocatable,save::c5u1,c5u2
   ! nodes of the current table interval of each subsection
   ! (DLA, IAEA, 19 Dec 2026)
   integer,parameter::nnu5mx=129
   integer,parameter::ndir5=2
   integer,parameter::npas5=6
   real(kr),parameter::tol5=5.e-4_kr
   real(kr),parameter::flr5=1.e-6_kr
   real(kr)::awr,awfac,aw1fac,z,za
   integer,parameter::nkmax=12
   integer::loc(nkmax)
   integer,save::iiu5(nkmax)=0,nnu5(nkmax)=0,nru5(nkmax)=0
   logical,save::oku5(nnu5mx,nkmax)
   real(kr),save::enu5(nnu5mx,nkmax),dnu5(nnu5mx,nkmax)
   real(kr)::d1(nkmax),d2(nkmax),e1(nkmax),e2(nkmax)
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::step=1.5e0_kr
   real(kr),parameter::stepn=1.1e0_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   ! kick of the charged particles integrated over the neutrons of the
   ! file (DLA, IAEA, 24 Dec 2026)
   logical::lk5
   ! probabilities of the subsections normalized to their sum
   ! (DLA, IAEA, 25 Dec 2026)
   real(kr)::psum5
   logical,save::lpm5=.false.
   real(kr),parameter::ptol5=1.e-5_kr
   save nktot,awr,awfac,aw1fac,z,za,mtt,nun,lfis,lbk91,lk5
   save loc,d1,d2,e1,e2,mf1,mt1

   !--initialize if e=0.
   if (e.eq.zero) then
      iiu5=0
      nnu5=0
      nru5=0
      lpm5=.false.
      l=1
      call rpopen(mtd)
      if ((mtd.lt.18.or.mtd.gt.21).and.mtd.ne.38) then
         yld=1
         if (mtd.eq.16.or.mtd.eq.30) yld=2
         if (mtd.eq.24.or.mtd.eq.26) yld=2
         if (mtd.eq.11.or.mtd.eq.41) yld=2
         if (mtd.eq.17.or.mtd.eq.25) yld=3
         if (mtd.eq.38.or.mtd.eq.42) yld=3
         if (mtd.eq.37) yld=4
         ! mt152-200, 875-891: number of emitted neutrons (DLA, IAEA)
         if (mtd.gt.100) then
            call mulpart(mtd,nnm,ncm,zcm,acm)
            yld=max(1,nnm)
         endif
      else
         mf1=1
         mt1=452
         if (nply.gt.0) mt1=456
         ! delayed neutrons are treated the same as fast neutrons.
         ! this will cause a slight overestimate of en for fission.
         ! ... but when nply.ne.0, use prompt neutron data only
         call hgtyld(e,enext,idis,yld,matd,mf1,mt1,nscr,b,nbmax)
      endif
      ! File 4 angular distribution of the emitted neutrons, used to
      ! correct the isotropic recoil of tabdmn/anadmn (neutron-only,
      ! non-fission reactions).  Must precede the reading of File 5. (DLA, IAEA)
      n4e=0
      call mulpart(mtd,nnm,ncm,zcm,acm)
      ! also for the reactions with neutrons and charged particles
      ! which the evaluation does not describe: their neutrons are now
      ! followed with their directions (lk5) (DLA, IAEA, 24 Dec 2026)
      if (idame.gt.0.and.(ncm.eq.0.or.nnm.ge.1).and.&
        (mtd.lt.18.or.mtd.gt.21).and.mtd.ne.38) call anitab(nin,matd,mtd)
      mfd=5
      call findf(matd,mfd,mtd,nin)
      call contio(nin,0,0,c(l),nb,nw)
      nktot=nint(c(5))
      if (nktot.gt.nkmax) call error('conbar','nktot gt nkmax.',' ')
      awr=c(2)
      awfac=1/awr
      aw1fac=1/(awr+1)
      iz=nint(c(1)/1000)
      z=iz
      za=c(1)
      ! the residual of the continuum mt91 breaks up (flag LR): damage
      ! of its fragments (cvdam) (DLA, IAEA, 18 Dec 2026)
      lbk91=.false.
      if (idame.gt.0.and.mtd.eq.91) then
         call brkset(lrbk,mtd,z,awr)
         lbk91=nbk.gt.0
      endif
      ! damage treatment: mtt=mtd for reactions with charged particles
      ! (capmul); otherwise the neutron spectrum is used with nun
      ! neutrons (tabdmn/anadmn).  The LANL code treated (n,np), (n,na),
      ! (n,nd), (n,nt), (n,n3He) as (n,p), ... (neutron ignored, residual
      ! mass A) and the other (n,nX) reactions and (n,2n), (n,3n), (n,4n)
      ! as the emission of a single neutron (residual mass A). (DLA, IAEA)
      mtt=0
      call mulpart(mtd,nnm,ncm,zcm,acm)
      if (ncm.gt.0) mtt=mtd
      nun=max(1,nnm)
      ! reactions with neutrons and charged particles not described: the
      ! kick of the charged particles at every momentum node of the
      ! neutrons of the file (tabdmn, anadmn, cvdam with lcpk; cpkdam),
      ! i.e. integrated over the spectrum and the directions of the
      ! neutrons, with what each neutron energy leaves.  It was capmul
      ! with one neutron energy (the mean of an evaporation spectrum,
      ! then the mean of the file): against a Monte Carlo of the emission
      ! with the neutron spectrum of the file the damage per reaction was
      ! off by up to 6.6 % (evaporation mean) and 2.6 % (mean of the
      ! file).  Several neutrons: independent neutrons of the spectrum of
      ! the file, as for (n,2n).  (DLA, IAEA, 24 Dec 2026)
      lk5=mtt.gt.0.and.nnm.ge.1.and.nnm.le.16
      lfis=((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38)
      ne=0
      il=1
      ik=0
      do while (ik.lt.nktot)
         ik=ik+1
         d2(ik)=0
         e2(ik)=0
         loc(ik)=il
         l=il
         call tab1io(nin,0,0,c(l),nb,nw)
         l=l+nw
         do while (nb.ne.0)
            call moreio(nin,0,0,c(l),nb,nw)
            l=l+nw
         enddo
         lf=nint(c(il+3))
         il=l

         !--analytic subsection.
         if (lf.gt.1) then
            ! anadmn computes the damage for LF=5, 7, 9,
            ! 11 and 12 (the other analytic laws are not ENDF-6 laws)
            ! (DLA, IAEA, Oct 2026)
            if (idame.gt.0.and.mtt.eq.0.and.lf.ne.5.and.lf.ne.7.and.&
              lf.ne.9.and.lf.ne.11.and.lf.ne.12) then
               write(strng,'(''mf5, mt'',i3,'' analytic law lf='',i2)')&
                 mtd,lf
               call mess('conbar',strng,&
                 'damage of this subsection not computed')
            endif
            if (lf.eq.3) then
               t1=(awr*awr+1)*aw1fac*aw1fac
               t2=awr*aw1fac
            else
               call tab1io(nin,0,0,c(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  if (l.gt.ncmax) call error('conbar',&
                    'insufficient storage for raw endf data.',' ')
                  call moreio(nin,0,0,c(l),nb,nw)
                  l=l+nw
               enddo
               il=l
               if (lf.eq.5.or.lf.eq.11) then
                  call tab1io(nin,0,0,c(l),nb,nw)
                  l=l+nw
                  do while (nb.ne.0)
                     if (l.gt.ncmax) call error('conbar',&
                       'insufficient storage for raw endf data.',' ')
                     call moreio(nin,0,0,c(l),nb,nw)
                     l=l+nw
                  enddo
                  il=l
               endif
            endif

         !--tabulated subsection
         else
            call tab2io(nin,0,0,c(l),nb,nw)
            ne=nint(c(l+5))
            l=l+nw
            nne=0
            lnow=l
            iraw=lnow+3*ne

            !--read spectrum for each incident energy
            !--compute heating and damage contributions
            do while (nne.lt.ne)
               l=iraw
               if (l+npage+50.gt.ncmax) call error('conbar',&
                 'insufficient storage for raw endf data.',' ')
               call tab1io(nin,0,0,c(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  if (l.gt.ncmax) call error('conbar',&
                    'insufficient storage for raw endf data.',' ')
                  call moreio(nin,0,0,c(l),nb,nw)
                  l=l+nw
               enddo
               nne=nne+1
               ehi=c(iraw+1)
               call tabbar(fhi,c(iraw),lf)
               dhi=0
               ! the damage of the table does not depend on the grid:
               ! that of the first pass is used in the second pass of
               ! the common grid (DLA, IAEA, 23 Dec 2026)
               lrp5=.false.
               if (idame.ne.0) call rpget(ehi,dhi,lrp5)
               if (idame.ne.0.and..not.lrp5) then
                  if (mtt.gt.0.and..not.lk5) then
                     ! with the mean neutron energy of the table
                     ! (DLA, IAEA, 24 Dec 2026)
                     call capmul(ehi,dhi,q,za,awr,mtt,fhi)
                  else if (lfis) then
                     ! fission: recoil of the fissioning
                     ! nucleus (mass awr) from one neutron, as the former tabdam,
                     ! with the integration of tabdmn (normalized,
                     ! interpolation laws of the data) (DLA, IAEA, 5 Oct 2026)
                     call tabdmn(ehi,dhi,z,awr,1,c(iraw))
                  else
                     ! exact recoil of the nun neutrons (DLA, IAEA, Oct 2026)
                     lcvx=nun.le.16
                     lbkc=lbk91.and.lcvx
                     if (lk5) call cpkset(mtt,za,awr,q)
                     lcpk=lk5
                     call tabdmn(ehi,dhi,z,awr,nun,c(iraw))
                     lcvx=.false.
                     lbkc=.false.
                     lcpk=.false.
                  endif
                  call rpput(ehi,dhi)
               endif
               c(lnow+3*(nne-1))=ehi
               c(lnow+3*(nne-1)+1)=fhi
               c(lnow+3*(nne-1)+2)=dhi
               iraw=l
            enddo
            il=iraw
            ! threshold placeholders above the threshold
            ! (DLA, IAEA, 21 Dec 2026)
            if (e0mk.gt.zero.and.nint(c(lnow-1)).ne.1)&
              call mrk5(ne,c(lnow))
         endif
      enddo
      return
   endif

   !--normal entry.
   enext=emax
   idis=0
   ebar=0
   dame=0

   !--get energy dependent yld.
   if (mtd.eq.18.or.mtd.eq.19.or.mtd.eq.20.or.mtd.eq.21.or.mtd.eq.38) then
      mf1=1
      call hgtyld(e,enext,idis,yld,matd,mf1,mt1,nscr,b,nbmax)
   endif

   !--loop over subsections.
   psum5=0
   do ik=1,nktot
      lnow=loc(ik)
      lf=nint(c(lnow+3))

      !--interpolate for fractional probability.
      ip=2
      ir=1
      call terpa(pe,e,eihi,idisc,c(lnow),ip,ir)
      psum5=psum5+pe
      if (abs(eihi-enext).lt.small*enext.and.idisc.gt.idis) idis=idisc
      if (eihi.lt.enext*(1-small)) idis=idisc
      if (eihi.lt.enext*(1-small)) enext=eihi
      nr=nint(c(lnow+4))
      np=nint(c(lnow+5))
      ll=lnow+6+2*nr+2*(np-1)
      etp=c(ll)
      if (pe.gt.zero) then

         !--tabulated subsection.
         !--interpolate for results
         if (lf.eq.1) then
            lnow=lnow+6+2*nr+2*np
            ne=nint(c(lnow+5))
            nnr=nint(c(lnow+4))
            inn=2
            intf5=nint(c(lnow+7))
            lnow=lnow+6+2*nnr
            ! the table has ne entries (e,ebar,dame) at
            ! lnow+3*(ie-1); outside its range the first or the last
            ! entry is used (iout=1).  The LANL code tested entry ie+1
            ! up to ie=ne, i.e. one entry beyond the table, and used it
            ! to interpolate above the last incident energy; below the
            ! first one it extrapolated linearly. (DLA, IAEA, Oct 2026)
            ii=0
            iout=0
            if (ne.le.1.or.e.lt.c(lnow)*(1-small)) then
               ii=lnow
               iout=1
            else
               do ie=2,ne
                  if (c(lnow+3*(ie-1)).ge.e*(1-small)) then
                     ii=lnow+3*(ie-2)
                     exit
                  endif
               enddo
               if (ii.eq.0) then
                  ii=lnow+3*(ne-1)
                  iout=1
               endif
            endif
            if (iout.eq.0) then
               call terp1(c(ii),c(ii+1),c(ii+3),c(ii+4),e,f,inn)
            else
               f=c(ii+1)
            endif
            ! unit base between the incident energies of the table
            ! (the code interpolated the mean energy and the damage of
            ! the tables lin-lin, as LANL; not from a degenerate
            ! threshold table, ubdeg) (DLA, IAEA, 19 Dec 2026)
            lub5=.false.
            if (iout.eq.0.and.c(ii+3).gt.c(ii).and.e.gt.c(ii).and.&
              e.lt.c(ii+3)) then
               jr1=lnow+3*ne
               do jj=1,(ii-lnow)/3
                  jr1=jr1+6+2*nint(c(jr1+4))+2*nint(c(jr1+5))
               enddo
               jr2=jr1+6+2*nint(c(jr1+4))+2*nint(c(jr1+5))
               w5=(e-c(ii))/(c(ii+3)-c(ii))
               if (mod(intf5,10).eq.3.or.mod(intf5,10).eq.5)&
                 w5=log(e/c(ii))/log(c(ii+3)/c(ii))
               if (mod(intf5,10).eq.1) w5=0
               ya0=c(jr1+6+2*nint(c(jr1+4)))
               ya1=c(jr1+4+2*nint(c(jr1+4))+2*nint(c(jr1+5)))
               yb0=c(jr2+6+2*nint(c(jr2+4)))
               yb1=c(jr2+4+2*nint(c(jr2+4))+2*nint(c(jr2+5)))
               if (ya1.gt.ya0.and.yb1.gt.yb0.and.&
                 (ya1-ya0).ge.ubdeg*(yb1-yb0)) then
                  lub5=.true.
                  yx0=ya0+w5*(yb0-ya0)
                  yx1=ya1+w5*(yb1-ya1)
                  f=yx0+(yx1-yx0)*((1-w5)*(c(ii+1)-ya0)/(ya1-ya0)&
                    +w5*(c(ii+4)-yb0)/(yb1-yb0))
               endif
            endif
            ebar=ebar+f*pe
            if (idame.ne.0) then
               if (iout.eq.0) then
                  call terp1(c(ii),c(ii+2),c(ii+3),c(ii+5),e,d,inn)
               else
                  d=c(ii+2)
               endif
               ! with the mean neutron energy of the spectrum at e
               ! (DLA, IAEA, 24 Dec 2026)
               ! lk5: integrated over the neutrons of the file, as the
               ! neutron-only reactions (below); where the spectrum is
               ! not moved by unit base (interval that starts at a
               ! threshold table, ends of the table) the model with the
               ! mean energy, scaled to the integrated values of the
               ! table energies (k5scal) (DLA, IAEA, 24 Dec 2026)
               if (mtt.gt.0.and.xsnow.gt.zero) then
                  if (.not.lk5) then
                     call capmul(e,d,q,za,awr,mtt,f)
                  else if (.not.lub5) then
                     call k5scal(e,d,f)
                  endif
               endif
               if ((mtt.eq.0.or.lk5).and.lub5.and.xsnow.gt.zero) then
                  if (ii.ne.iiu5(ik)) then
                     iiu5(ik)=ii
                     nnu5(ik)=0
                     nru5(ik)=0
                  endif
                  nru5(ik)=nru5(ik)+1
                  if (nnu5(ik).eq.0.and.nru5(ik).gt.ndir5) call ub5nod
                  if (nnu5(ik).eq.0) then
                     call ub5ex(e,d)
                  else
                     call ub5int(e,d)
                  endif
               endif
               dame=dame+d*pe
            endif

         !--analytic subsection.
         else
            call anabar(s,e,c(lnow),t1,t2)
            ebar=ebar+s*pe
            if (idame.ne.0) then
               if (mtt.gt.0.and.lk5) then
                  ! integrated over the neutrons of the analytic
                  ! spectrum, at every energy (DLA, IAEA, 24 Dec 2026)
                  d=0
                  if (xsnow.gt.zero) then
                     lcvx=.true.
                     call cpkset(mtt,za,awr,q)
                     lcpk=.true.
                     call anadmn(e,d,z,awr,nun,c(lnow))
                     lcvx=.false.
                     lcpk=.false.
                  endif
                  dame=dame+d*pe
               else if (mtt.gt.0) then
                  ! (the LANL code overwrote dame here: call capdam(e,dame,...))
                  ! (DLA, IAEA)
                  ! with the mean neutron energy of the analytic
                  ! spectrum (DLA, IAEA, 24 Dec 2026)
                  call capmul(e,d,q,za,awr,mtt,s)
                  dame=dame+d*pe
               else
                  if (e.ge.e2(ik)*(1-small)) then
                     idone=0
                     do while (idone.eq.0)
                        d1(ik)=d2(ik)
                        e1(ik)=e2(ik)
                        ! energy step 1.1 and anadmn; fission
                        ! uses anadmn with one neutron (DLA, IAEA, Oct 2026)
                        e2(ik)=stepn*e1(ik)
                        if (e2(ik).gt.etp*(1+small)) e2(ik)=etp
                        if (e1(ik).eq.zero) e2(ik)=e
                        lcvx=(.not.lfis).and.nun.le.16
                        lbkc=lbk91.and.lcvx
                        call anadmn(e2(ik),d2(ik),z,awr,nun,c(lnow))
                        lcvx=.false.
                        lbkc=.false.
                        if (abs(e2(ik)-etp).lt.small*etp) then
                           idone=1
                        else
                           if (e1(ik).ne.zero.and.&
                             e.le.e2(ik)*(1+small)) idone=1
                        endif
                     enddo
                  endif
                  call terp1(e1(ik),d1(ik),e2(ik),d2(ik),e,d,2)
                  dame=dame+d*pe
               endif
            endif
         endif
      endif
   enddo

   !--probabilities of the subsections that do not add up to 1 at e
   !--(ENDF-102 5.1): normalized to their sum, with a message.  The
   !--code used them as given, as the LANL code (ENDF/B-VIII.1 O-18:
   !--0.5 with one subsection in every File 5 section, half of the
   !--mean neutron energy and of the damage) (DLA, IAEA, 25 Dec 2026)
   if (psum5.gt.zero.and.abs(psum5-1).gt.ptol5) then
      ebar=ebar/psum5
      dame=dame/psum5
      if (.not.lpm5) then
         write(strng,'(''mf5 mt'',i3,'': probabilities add up to'',&
           &f8.4,'' at'',1p,e10.3,'' eV'')') mtd,psum5,e
         call mess('conbar',strng,'normalized to 1')
         lpm5=.true.
      endif
   endif
   return

   contains

      subroutine k5scal(ex,dx,fx)
      !----------------------------------------------------------------
      ! Damage at ex of a reaction with charged particles not described
      ! where the spectrum is not moved by unit base (entry ii of the
      ! table, and ii+3 when ex is inside the interval): the model with
      ! the mean neutron energy fx (capmul) times the ratio of the
      ! damage integrated over the neutrons to that model at the table
      ! energies, linear in ex between them.  The value is that of the
      ! tables at their energies.  (DLA, IAEA, 24 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,dx,fx
      real(kr)::dm,da,db,ra,rb
      call capmul(ex,dm,q,za,awr,mtt,fx)
      call capmul(c(ii),da,q,za,awr,mtt,c(ii+1))
      ra=1
      if (da.gt.zero) ra=c(ii+2)/da
      if (iout.eq.0.and.c(ii+3).gt.c(ii)) then
         call capmul(c(ii+3),db,q,za,awr,mtt,c(ii+4))
         rb=1
         if (db.gt.zero) rb=c(ii+5)/db
         if (da.le.zero) ra=rb
         ra=ra+(rb-ra)*(ex-c(ii))/(c(ii+3)-c(ii))
      endif
      dx=dm*ra
      return
      end subroutine k5scal

      subroutine ub5ex(ex,dx)
      !----------------------------------------------------------------
      ! Damage at the incident energy ex inside the current table
      ! interval (entries ii, ii+3; raw tables jr1, jr2): the two
      ! spectra moved to the unit-base range of ex (ubtab5), tabdmn of
      ! each, weighted.  (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,dx
      real(kr)::wx,x0,x1,da,db
      wx=(ex-c(ii))/(c(ii+3)-c(ii))
      if (mod(intf5,10).eq.3.or.mod(intf5,10).eq.5)&
        wx=log(ex/c(ii))/log(c(ii+3)/c(ii))
      if (mod(intf5,10).eq.1) wx=0
      x0=ya0+wx*(yb0-ya0)
      x1=ya1+wx*(yb1-ya1)
      call ubtab5(c(jr1),x0,x1,c5u1)
      call ubtab5(c(jr2),x0,x1,c5u2)
      if (lfis) then
         call tabdmn(ex,da,z,awr,1,c5u1)
         call tabdmn(ex,db,z,awr,1,c5u2)
      else
         lcvx=nun.le.16
         lbkc=lbk91.and.lcvx
         if (lk5) call cpkset(mtt,za,awr,q)
         lcpk=lk5
         call tabdmn(ex,da,z,awr,nun,c5u1)
         call tabdmn(ex,db,z,awr,nun,c5u2)
         lcvx=.false.
         lbkc=.false.
         lcpk=.false.
      endif
      dx=da+wx*(db-da)
      return
      end subroutine ub5ex

      subroutine ub5par(i,ex,dx)
      !----------------------------------------------------------------
      ! Parabola through the nodes i, i+1, i+2 of subsection ik at ex.
      !----------------------------------------------------------------
      integer::i
      real(kr)::ex,dx
      real(kr)::x1,x2,x3
      x1=enu5(i,ik)
      x2=enu5(i+1,ik)
      x3=enu5(i+2,ik)
      dx=(ex-x2)*(ex-x3)/((x1-x2)*(x1-x3))*dnu5(i,ik)&
        +(ex-x1)*(ex-x3)/((x2-x1)*(x2-x3))*dnu5(i+1,ik)&
        +(ex-x1)*(ex-x2)/((x3-x1)*(x3-x2))*dnu5(i+2,ik)
      return
      end subroutine ub5par

      subroutine ub5nod
      !----------------------------------------------------------------
      ! Nodes of the current table interval of subsection ik (see
      ! ub6nod of sixbar).  (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      integer::i,n2,ipas,nbad,n
      logical::cv
      real(kr)::eq1,dq1,eq3,dq3,dp,dfl
      real(kr)::e2n(nnu5mx),d2n(nnu5mx)
      logical::o2(nnu5mx)
      enu5(1,ik)=c(ii)
      dnu5(1,ik)=c(ii+2)
      enu5(3,ik)=c(ii+3)
      dnu5(3,ik)=c(ii+5)
      enu5(2,ik)=(c(ii)+c(ii+3))/2
      call ub5ex(enu5(2,ik),dnu5(2,ik))
      n=3
      oku5(1,ik)=.false.
      dfl=flr5*max(abs(c(ii+2)),abs(c(ii+5)),abs(dnu5(2,ik)))
      do ipas=1,npas5
         nbad=0
         do i=1,n-2,2
            if (.not.oku5(i,ik)) nbad=nbad+1
         enddo
         if (nbad.eq.0) exit
         if (n+2*nbad.gt.nnu5mx) exit
         n2=0
         do i=1,n-2,2
            if (oku5(i,ik)) then
               e2n(n2+1:n2+2)=enu5(i:i+1,ik)
               d2n(n2+1:n2+2)=dnu5(i:i+1,ik)
               o2(n2+1)=.true.
               n2=n2+2
            else
               eq1=(enu5(i,ik)+enu5(i+1,ik))/2
               call ub5ex(eq1,dq1)
               call ub5par(i,eq1,dp)
               cv=abs(dq1-dp).le.tol5*abs(dq1)+dfl
               eq3=(enu5(i+1,ik)+enu5(i+2,ik))/2
               call ub5ex(eq3,dq3)
               call ub5par(i,eq3,dp)
               cv=cv.and.abs(dq3-dp).le.tol5*abs(dq3)+dfl
               e2n(n2+1)=enu5(i,ik)
               d2n(n2+1)=dnu5(i,ik)
               e2n(n2+2)=eq1
               d2n(n2+2)=dq1
               e2n(n2+3)=enu5(i+1,ik)
               d2n(n2+3)=dnu5(i+1,ik)
               e2n(n2+4)=eq3
               d2n(n2+4)=dq3
               o2(n2+1)=cv
               o2(n2+3)=cv
               n2=n2+4
            endif
         enddo
         n2=n2+1
         e2n(n2)=enu5(n,ik)
         d2n(n2)=dnu5(n,ik)
         n=n2
         enu5(1:n,ik)=e2n(1:n)
         dnu5(1:n,ik)=d2n(1:n)
         oku5(1:n,ik)=o2(1:n)
      enddo
      nnu5(ik)=n
      return
      end subroutine ub5nod

      subroutine ub5int(ex,dx)
      !----------------------------------------------------------------
      ! Damage at ex from the nodes of subsection ik: parabola of its
      ! segment, or the straight line between the two nearest nodes
      ! where the segment did not converge.  (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,dx
      integer::i,j
      real(kr)::t
      i=1
      do while (i.lt.nnu5(ik)-2.and.ex.gt.enu5(i+2,ik))
         i=i+2
      enddo
      if (oku5(i,ik)) then
         call ub5par(i,ex,dx)
      else
         j=i
         if (ex.gt.enu5(i+1,ik)) j=i+1
         t=(ex-enu5(j,ik))/(enu5(j+1,ik)-enu5(j,ik))
         dx=dnu5(j,ik)+t*(dnu5(j+1,ik)-dnu5(j,ik))
      endif
      return
      end subroutine ub5int

   end subroutine conbar

   subroutine hgtyld(e,enext,idis,yld,mat,mf,mt,itape,a,na)
   !-------------------------------------------------------------------
   ! Retrieve or compute yield for requested mat,mf,mt on itape.
   ! If mt=455, retrieve delayed neutron time constants.
   ! Initialize if e=0.
   !-------------------------------------------------------------------
   use util ! provides error
   use endf ! provides endf routines and variables
   ! externals
   integer::idis,mat,mf,mt,itape,na
   real(kr)::e,enext,yld,a(*)
   ! internals
   integer::nb,nw,lnu,lnd,loc,ip,ir,nr,i,nc
   real(kr)::term
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::zero=0
   save lnu,ip,ir

   !--initialize.
   if (e.eq.zero) then
      call findf(mat,mf,mt,itape)
      call contio(itape,0,0,a,nb,nw)
      lnu=nint(a(4))
      if (mth.eq.455) then
         loc=1
         call listio(itape,0,0,a(loc),nb,nw)
         loc=loc+nw
         do while (nb.ne.0)
            call moreio(itape,0,0,a(loc),nb,nw)
            loc=loc+nw
         enddo
         lnd=nint(a(5))
         if (lnd.ne.6.and.lnd.ne.8)&
           call error('hgtyld','illegal lnd, must be 6 or 8',' ')
         loc=1
         call tab1io(itape,0,0,a(loc),nb,nw)
         loc=loc+nw
         if (loc.gt.na) call error('hgtyld','storage exceeded.',' ')
         do while (nb.ne.0)
            call moreio(itape,0,0,a(loc),nb,nw)
            loc=loc+nw
            if (loc.gt.na) call error('hgtyld','storage exceeded.',' ')
         enddo
         na=loc-1
         ip=2
         ir=1
         nr=nint(a(5))
         enext=a(7+2*nr)
      else
         lnd=0
         loc=1
         if (lnu.ne.1) then
            call tab1io(itape,0,0,a(loc),nb,nw)
            loc=loc+nw
            if (loc.gt.na) call error('hgtyld','storage exceeded.',' ')
            do while (nb.ne.0)
               call moreio(itape,0,0,a(loc),nb,nw)
               loc=loc+nw
               if (loc.gt.na) call error('hgtyld','storage exceeded.',' ')
            enddo
            na=loc-1
            ip=2
            ir=1
            nr=nint(a(5))
            enext=a(7+2*nr)
         else
            loc=1
            call listio(itape,0,0,a(loc),nb,nw)
            loc=loc+nw
            na=nw
            do while (nb.ne.0)
               call moreio(itape,0,0,a(loc),nb,nw)
               loc=loc+nw
               na=na+nw
            enddo
            enext=emax
         endif
      endif
      idis=0
      return
   endif

   !--tabulated data.
   if (lnu.ne.1) then
      call terpa(yld,e,enext,idis,a,ip,ir)

   !--polynomial data.
   else
      yld=a(7)
      term=1
      nc=nint(a(5))
      do i=2,nc
         term=term*e
         yld=yld+a(i+6)*term
      enddo
      enext=emax
      idis=0
   endif
   return
   end subroutine hgtyld

   subroutine anabar(s,e,a,t1,t2)
   !-------------------------------------------------------------------
   ! Compute mean energy for an analytic section of File 5.
   !-------------------------------------------------------------------
   use physics ! provides pi
   use endf    ! provides terpa
   ! externals
   real(kr)::s,e,a(*),t1,t2
   ! internals
   integer::lf,nr,np,lnext,ip,ir,idis,nrn,npn,lnxt,i,ipg,irg
   real(kr)::u,theta,enext,b1,b2,b3,expa,test,b,rpi2
   real(kr)::xmx,s0,s1,x,w,g,ep
   integer,parameter::nsim=400
   integer,parameter::nsim5=2000
   real(kr),parameter::thrhaf=1.5e0_kr
   real(kr),parameter::zero=0
   rpi2=sqrt(pi)/2

   !--retrieve common factors.
   s=0
   u=a(1)
   if (e.le.u) return
   lf=nint(a(4))
   nr=nint(a(5))
   np=nint(a(6))
   lnext=7+2*nr+2*np
   ip=2
   ir=1
   call terpa(theta,e,enext,idis,a(lnext),ip,ir)

   !--law 3--discrete energy spectrum.
   if (lf.eq.3) then
      s=e*t1-t2*theta

   !--law 5--general evaporation spectrum.
   else if (lf.eq.5) then
      ! g(x) truncated at x=(e-u)/theta (ENDF-6: the
      ! secondary energy is limited to e-u); the original code used
      ! the mean of the whole table (tabbar) (DLA, IAEA, Oct 2026)
      nrn=nint(a(lnext+4))
      npn=nint(a(lnext+5))
      lnxt=lnext+2*nrn+2*npn+6
      if (theta.gt.zero) then
         xmx=a(lnxt+6+2*nint(a(lnxt+4))+2*(nint(a(lnxt+5))-1))
         xmx=min(xmx,(e-u)/theta)
         if (xmx.gt.zero) then
            s0=0
            s1=0
            ipg=2
            irg=1
            do i=0,nsim5
               x=xmx*i/nsim5
               w=2
               if (mod(i,2).eq.1) w=4
               if (i.eq.0.or.i.eq.nsim5) w=1
               call terpa(g,x,enext,idis,a(lnxt),ipg,irg)
               if (g.lt.zero) g=0
               s0=s0+w*g
               s1=s1+w*g*x
            enddo
            if (s0.gt.zero) s=theta*s1/s0
         endif
      endif

   !--law 7--simple fission spectrum.
   else if (lf.eq.7) then
      if (theta.ne.zero) then
         b1=(e-u)/theta
         b2=sqrt(b1)
         b3=exp(-b1)
         expa=exp(-b2*b2)
         s=theta*(thrhaf-b1*b2*b3/(rpi2*(1-expa*rerfc(b2))-b2*b3))
      endif

   !--law 9--evaporation spectrum.
   else if (lf.eq.9) then
      if (theta.ne.zero) then
         b1=(e-u)/theta
         b2=sqrt(b1)
         b3=exp(-b1)
         test=1
         test=test/1000
         if (b1.ge.test) then
            s=theta*(2-b1*b1*b3/(1-(b1+1)*b3))
         else
            s=4*(e-u)/3
         endif
      endif

   !--law 11--energy-dependent watt spectrum.
   else if (lf.eq.11) then
      nrn=nint(a(lnext+4))
      npn=nint(a(lnext+5))
      lnxt=lnext+6+2*nrn+2*npn
      ip=2
      ir=1
      call terpa(b,e,enext,idis,a(lnxt),ip,ir)
      s=theta*(thrhaf+theta*b/4)
      ! Watt spectrum truncated at e-u (ENDF-6); the
      ! analytic mean above is used when the truncation is negligible
      ! (DLA, IAEA, Oct 2026)
      if (theta.gt.zero.and.b.ge.zero) then
         x=(sqrt(50*theta)+theta*sqrt(b)/2)**2
         if (e-u.lt.x) then
            x=e-u
            s0=0
            s1=0
            do i=0,nsim
               ep=x*i/nsim
               w=2
               if (mod(i,2).eq.1) w=4
               if (i.eq.0.or.i.eq.nsim) w=1
               g=exp(-ep/theta)*sinh(sqrt(b*ep))
               s0=s0+w*g
               s1=s1+w*g*ep
            enddo
            if (s0.gt.zero) s=s1/s0
         endif
      endif

   !--law 12--energy dependent fission neutron spectrum (madland-nix)
   else if (lf.eq.12) then
          s=((a(lnext)+a(lnext+1))/2)+(4*theta/3)
   endif
   return

   contains
      real(kr) function r(z)
      real(kr)::z
      real(kr),parameter::a0=.3275911e0_kr
      r=1/(1+a0*abs(z))
      return
      end function r

      real(kr) function rerfc(z)
      real(kr)::z
      real(kr),parameter::a1=.254829592e0_kr
      real(kr),parameter::a2=-.284496736e0_kr
      real(kr),parameter::a3=1.421413741e0_kr
      real(kr),parameter::a4=-1.453152027e0_kr
      real(kr),parameter::a5=1.061405429e0_kr
      rerfc=r(z)*(a1+r(z)*(a2+r(z)*(a3+r(z)*(a4+a5*r(z)))))
      return
      end function rerfc

   end subroutine anabar

   subroutine anadmn(e,d,z,awr,nu,a)
   !-------------------------------------------------------------------
   ! Damage energy for an analytic File 5 section of a reaction that
   ! emits nu neutrons and no charged particle.  Same as the former anadam,
   ! with the momenta of the nu neutrons added incoherently, residual
   ! mass ar=awr+1-nu, and the Lindhard constants set for the residual.
   ! the spectrum is integrated with Simpson's rule (nsim
   ! intervals) and normalized; the adaptive trapezoidal rule of anadam
   ! (5% tolerance) gave errors of up to 2%.  The same rule gives the
   ! moments <ep> and <pz> used for the File 4 anisotropy correction
   ! (as in tabdmn).
   ! all the analytic laws (anadam and the previous anadmn
   ! gave no damage except for LF=9):
   !   LF=5  general, g(ep/theta(e)) tabulated, ep <= e-u
   !   LF=7  Maxwell, sqrt(ep) exp(-ep/theta), ep <= e-u
   !   LF=9  evaporation, ep exp(-ep/theta), ep <= e-u
   !   LF=11 Watt, exp(-ep/a) sinh(sqrt(b ep)), ep <= e-u
   !   LF=12 Madland-Nix, (g(ep,efl)+g(ep,efh))/2 with
   !         g(ep,ef)=[u2**1.5 E1(u2) - u1**1.5 E1(u1) + gam(1.5,u2)
   !         - gam(1.5,u1)]/(3 sqrt(ef tm)), u1,2=(sqrt(ep)-+sqrt(ef))**2/tm
   ! The shapes need not be normalized (the integral is normalized).
   ! (lcvx, set by conbar except for fission): the recoil of
   ! the nu independent neutrons is computed exactly as in tabdmn, with
   ! nodes at the Simpson points (dirnod, cvcmp, cvdam).
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   use endf ! provides terpa
   ! externals
   integer::nu
   real(kr)::e,d,z,awr,a(*)
   ! internals
   integer::nr,np,lf,lnext,ip,ir,idis,i,nrn,npn,lnxt,ns,ipg,irg
   real(kr)::u,awfac,test,theta,enext,ep,ar,dum,emx
   real(kr)::s0,s1,sz,w,p0,eri,era,bw,efl,efh,xmx,f
   ! exact path (DLA, IAEA, Oct 2026)
   integer::m,nsv(16),iov(16)
   real(kr)::cz(cvmx),ct(cvmx),cw(cvmx),erm
   integer,parameter::nsim=400
   integer,parameter::nsim5=2000
   real(kr),parameter::zero=0
   real(kr),parameter::delta=1.e-7_kr

   !--retrieve the spectrum parameters
   d=0
   u=a(1)
   nr=nint(a(5))
   np=nint(a(6))
   lf=nint(a(4))
   ar=awr+1-nu
   if (nu.le.1.or.ar.lt.0.5_kr) ar=awr
   awfac=1/ar
   dum=df(zero,z,ar,z,awr)
   if (lf.ne.5.and.lf.ne.7.and.lf.ne.9.and.lf.ne.11.and.lf.ne.12) return
   test=10
   if (lf.ne.12) then
      if (e.le.u) return
      if ((e-u).lt.delta*e) return
      if ((e-u).lt.test) return
   endif
   lnext=7+2*nr+2*np
   ip=2
   ir=1
   call terpa(theta,e,enext,idis,a(lnext),ip,ir)
   if (theta.le.zero) return
   ns=nsim
   bw=0
   efl=0
   efh=0
   lnxt=0
   if (lf.eq.5.or.lf.eq.11) then
      nrn=nint(a(lnext+4))
      npn=nint(a(lnext+5))
      lnxt=lnext+6+2*nrn+2*npn
   endif
   if (lf.eq.9.or.lf.eq.7) then
      emx=min(e-u,50*theta)
   else if (lf.eq.11) then
      ip=2
      ir=1
      call terpa(bw,e,enext,idis,a(lnxt),ip,ir)
      if (bw.lt.zero) bw=0
      emx=min(e-u,(sqrt(50*theta)+theta*sqrt(bw)/2)**2)
   else if (lf.eq.5) then
      ! last x of the g(x) table
      xmx=a(lnxt+6+2*nint(a(lnxt+4))+2*(nint(a(lnxt+5))-1))
      emx=min(e-u,theta*xmx)
      ns=nsim5
   else
      efl=a(lnext)
      efh=a(lnext+1)
      emx=(sqrt(max(efl,efh))+sqrt(50*theta))**2
   endif
   if (emx.le.zero) return

   !--Simpson integration over the secondary energy;
   !--Gauss-Legendre angle integration (tdfn)
   !--lcvx: laboratory momentum nodes at the Simpson
   !--points (dirnod) for the exact recoil of the nu neutrons (cvdam)
   ! (DLA, IAEA, Oct 2026)
   nfn=0
   s0=0
   s1=0
   sz=0
   ipg=2
   irg=1
   do i=0,ns
      ep=emx*i/ns
      w=2
      if (mod(i,2).eq.1) w=4
      if (i.eq.0.or.i.eq.ns) w=1
      if (lf.eq.9) then
         f=sed(e,ep,theta,u)
      else if (lf.eq.7) then
         f=sqrt(ep)*exp(-ep/theta)
      else if (lf.eq.11) then
         f=exp(-ep/theta)*sinh(sqrt(bw*ep))
      else if (lf.eq.5) then
         call terpa(f,ep/theta,enext,idis,a(lnxt),ipg,irg)
         if (f.lt.zero) f=0
      else
         f=(gmn(ep,efl,theta)+gmn(ep,efh,theta))/2
      endif
      w=w*f
      s0=s0+w
      if (lcvx) then
         call dirnod(e,ep,awr,w)
      else
         d=d+w*tdfn(e,ep,nu,z,ar,awr)
      endif
      s1=s1+w*ep
      if (n4e.gt.0.and..not.lcvx) sz=sz+w*anipz(e,ep,awr)
   enddo
   if (s0.le.zero) then
      d=0
      return
   endif
   ! exact recoil of the nu independent neutrons (tabdmn) (DLA, IAEA, Oct 2026)
   if (lcvx) then
      d=0
      call cvcmp(nfn,fnz,fnt,fnw,m,cz,ct,cw)
      if (m.gt.0) then
         do i=1,max(nu,1)
            nsv(i)=m
            iov(i)=0
         enddo
         call cvdam(max(nu,1),nsv,iov,cz,ct,cw,sqrt(2*e),z,ar,z,awr,d,erm)
      endif
      return
   endif
   d=d/s0
   ! anisotropy of the emitted neutrons (File 4), as in tabdmn
   if (n4e.gt.0.and.d.gt.zero) then
      s1=s1/s0
      sz=sz/s0
      p0=sqrt(2*e)
      eri=(e+nu*s1)*awfac
      era=(p0*p0-2*p0*nu*sz+2*nu*s1+nu*(nu-1)*sz*sz)*awfac/2
      if (era.gt.zero.and.eri.gt.zero) then
         d=d*df(era,z,ar,z,awr)/df(eri,z,ar,z,awr)
      endif
   endif
   return

   contains

      real(kr) function gmn(ep,ef,tm)
      ! Madland-Nix spectrum of one fragment (ENDF-6, File 5 LF=12) (DLA, IAEA)
      real(kr)::ep,ef,tm
      real(kr)::u1,u2
      gmn=0
      if (ef.le.zero.or.tm.le.zero.or.ep.lt.zero) return
      u1=(sqrt(ep)-sqrt(ef))**2/tm
      u2=(sqrt(ep)+sqrt(ef))**2/tm
      gmn=(u2**1.5_kr*e1x(u2)-u1**1.5_kr*e1x(u1)+gam15(u2)-gam15(u1))&
        /(3*sqrt(ef*tm))
      if (gmn.lt.zero) gmn=0
      end function gmn

      real(kr) function gam15(x)
      ! lower incomplete gamma function gamma(3/2,x) (DLA, IAEA)
      real(kr)::x
      real(kr),parameter::rpi2=0.886226925452758e0_kr
      gam15=rpi2*erf(sqrt(x))-sqrt(x)*exp(-x)
      end function gam15

      real(kr) function e1x(x)
      ! exponential integral E1(x), x>0 (0 for x=0, where x**1.5*E1
      ! vanishes); series for x<=1, continued fraction for x>1 (DLA, IAEA)
      real(kr)::x
      integer::k
      real(kr)::s,t,b,c,dd,h,an
      real(kr),parameter::euler=0.5772156649015329e0_kr
      real(kr),parameter::tiny=1.e-30_kr
      real(kr),parameter::eps=1.e-12_kr
      e1x=0
      if (x.le.zero) return
      if (x.le.1) then
         s=0
         t=1
         do k=1,100
            t=-t*x/k
            s=s+t/k
            if (abs(t/k).lt.eps*abs(s)) exit
         enddo
         e1x=-euler-log(x)-s
      else
         b=x+1
         c=1/tiny
         dd=1/b
         h=dd
         do k=1,200
            an=-real(k,kr)*k
            b=b+2
            dd=1/(an*dd+b)
            c=b+an/c
            h=h*c*dd
            if (abs(c*dd-1).lt.eps) exit
         enddo
         e1x=h*exp(-x)
      endif
      end function e1x

   end subroutine anadmn

   real(kr) function sed(e,ep,theta,u)
   !-------------------------------------------------------------------
   ! Secondary energy distribution function for anadmn.
   ! A Taylor expansion is used for small values to avoid overflow.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e,ep,theta,u
   ! internals
   real(kr)::xeu,aeu,test

   xeu=(e-u)/theta
   aeu=abs(xeu)
   test=1
   test=test/10000
   if (aeu.ge.test) then
      sed=ep*exp(-ep/theta)/(theta*theta*(1-exp(-xeu)*(1+xeu)))
   else
      sed=ep*exp(-ep/theta)/(theta*theta*xeu*xeu*(1-xeu)/2)
   endif
   return
   end function sed

  subroutine tabbar(f,a,law)
   !-------------------------------------------------------------------
   ! Compute mean energy for a tabulated section of File 5.
   ! (If law<0, the mean energy of a subsection of File 6
   ! can be computed using abs(law) as the interpolation law).
   !-------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::law
   real(kr)::f,a(*)
   ! internals
   integer::nr,np,ibase,ir,nbt,inn,ncyc,i
   real(kr)::xh,xhsq,yh,xl,xlsq,delxsq,yl,b
   real(kr)::alxl,alxh,alyl,alyh

   !--initialize.
   nbt=0
   if (law.gt.0.and.law.ne.1.and.law.ne.5)&
     call error('tabbar','coded for lf=1 and lf=5 only.',' ')
   if (law.ge.0) then
      f=0
      nr=nint(a(5))
      np=nint(a(6))
      ibase=6+2*nr
      ir=1
      nbt=nint(a(7))
      inn=nint(a(8))
      ncyc=2
   else
      f=0
      np=nint(a(6))
      inn=iabs(law)
      ncyc=nint(a(4))+2
      ibase=6
   endif
   xh=a(ibase+1)
   xhsq=xh*xh
   yh=a(ibase+2)

   !--accumulate contributions to integral.
   do i=2,np
      xl=xh
      xh=a(ibase+ncyc*(i-1)+1)
      xlsq=xhsq
      xhsq=xh*xh
      delxsq=xhsq-xlsq
      yl=yh
      yh=a(ibase+ncyc*(i-1)+2)
      if (law.gt.0.and.i.gt.nbt) then
         ir=ir+1
         nbt=nint(a(6+2*ir-1))
         inn=nint(a(6+2*ir))
      endif
      if (xl.ne.xh) then

         !--y is a constant.
         if (inn.eq.1) then
            f=f+yl*delxsq/2

         !--y is linear in x.
         else if (inn.eq.2) then
            b=(yh-yl)/(xh-xl)
            f=f+((yl-xl*b)*delxsq/2+b*(xh*xhsq-xl*xlsq)/3)

         !--y is linear in ln(x)
         else if (inn.eq.3) then
            alxl=log(xl)
            alxh=log(xh)
            b=(yh-yl)/(alxh-alxl)
            f=f+(yl-b*alxl+b/2)*delxsq/2+b*(xhsq*alxh-xlsq*alxl)/2

         !--ln(y) is linear in x
         else if (inn.eq.4) then
            alyl=log(yl)
            alyh=log(yh)
            b=(alyh-alyl)/(xh-xl)
            f=f+(yh*(b*xh-1)-yl*(b*xl-1))/b**2

         !--ln(y) is linear in ln(x)
         else if (inn.eq.5) then
            alxl=log(xl)
            alxh=log(xh)
            alyl=log(yl)
            alyh=log(yh)
            b=(alyh-alyl)/(alxh-alxl)
            f=f+yl*xlsq*((xh/xl)**(b+2)-1)/(b+2)
         endif
      endif
   enddo
   return
   end subroutine tabbar

   subroutine fis6tab(nin,matd,mtd,za,awr)
   !-------------------------------------------------------------------
   ! Fission given in File 6 without recoil: damage per
   ! fission at each incident energy of the first neutron subsection,
   ! with the same model as File 5 (conbar/tabdmn with one neutron):
   ! recoil of the fissioning nucleus (mass awr, charge z) from one
   ! neutron, emission isotropic in the frame of the data,
   !   lab (LCT=1, LAW=7): er=(e-2*sqrt(e*ep)*mu+ep)/awr
   !   CM  (LCT=2,3):      er=(awr**2*v**2-2*awr*v*u*mu+u**2)/(2*awr),
   !                       v=sqrt(2e)/(awr+1), u=sqrt(2ep)
   ! 8-point Gauss rule in mu and in each outgoing-energy panel (LEP law
   ! for LAW=1, the TAB1 laws for LAW=7, trapezoid in mu for LAW=7),
   ! normalized.  For LAW=7 the recoil is computed at the
   ! tabulated laboratory cosine (no isotropic average).  The other particles of the section (ternary p, t,
   ! alpha, photons) are not used.  Results in ef6, df6 (nf6 points).
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   use util ! provides error
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,matd,mtd
   real(kr)::za,awr
   ! internals
   integer::nb,nw,nk,lct,ik,l,law,izp,ne,ie,nd,na,nep,ncyc,j,iq
   integer::nmu,imu,nr1,np1,jr,lw,lep,i,done
   real(kr)::z,en,x1,x2,fa,fb,fx,s0,s1,dum,amu,amul,t0,t1,t0l,t1l,y,er
   real(kr),allocatable::b(:)
   integer,parameter::nbmax=2000000
   integer,parameter::nemax=2000
   real(kr),parameter::zero=0

   nf6=0
   if (allocated(ef6)) deallocate(ef6)
   if (allocated(df6)) deallocate(df6)
   allocate(ef6(nemax),df6(nemax))
   allocate(b(nbmax))
   z=int(za/1000)
   dum=df(zero,z,awr,z,awr)
   call findf(matd,6,mtd,nin)
   call contio(nin,0,0,b,nb,nw)
   lct=l2h
   nk=n1h
   done=0
   do ik=1,nk
      if (done.eq.1) exit
      l=1
      call tab1io(nin,0,0,b(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         call moreio(nin,0,0,b(l),nb,nw)
         l=l+nw
      enddo
      izp=nint(b(1))
      law=nint(b(4))
      if (law.eq.1.or.law.eq.2.or.law.eq.5) then
         call tab2io(nin,0,0,b(1),nb,nw)
         lep=nint(b(4))
         ne=nint(b(6))
         do ie=1,ne
            l=1
            call listio(nin,0,0,b(l),nb,nw)
            l=l+nw
            do while (nb.ne.0)
               if (l.gt.nbmax-10000) call error('fis6tab','storage',' ')
               call moreio(nin,0,0,b(l),nb,nw)
               l=l+nw
            enddo
            if (izp.eq.1.and.law.eq.1.and.nf6.lt.nemax) then
               en=b(2)
               nd=nint(b(3))
               na=nint(b(4))
               nep=nint(b(6))
               ncyc=na+2
               s0=0
               s1=0
               do j=1,min(nd,nep)
                  x1=b(6+ncyc*(j-1)+1)
                  fa=b(6+ncyc*(j-1)+2)
                  s0=s0+fa
                  s1=s1+fa*d1fis(en,x1,awr,z,lct)
               enddo
               do j=nd+2,nep
                  x1=b(6+ncyc*(j-2)+1)
                  x2=b(6+ncyc*(j-1)+1)
                  if (x2.le.x1) cycle
                  fa=b(6+ncyc*(j-2)+2)
                  fb=b(6+ncyc*(j-1)+2)
                  do iq=1,ng8
                     y=(x1+x2)/2+(x2-x1)/2*g8x(iq)
                     fx=fa
                     if (lep.ne.1) fx=fa+(fb-fa)*(y-x1)/(x2-x1)
                     s0=s0+g8w(iq)*(x2-x1)/2*fx
                     s1=s1+g8w(iq)*(x2-x1)/2*fx*d1fis(en,y,awr,z,lct)
                  enddo
               enddo
               nf6=nf6+1
               ef6(nf6)=en
               df6(nf6)=0
               if (s0.gt.zero) df6(nf6)=s1/s0
            endif
         enddo
         if (izp.eq.1.and.law.eq.1) done=1
      else if (law.eq.6) then
         call contio(nin,0,0,b,nb,nw)
      else if (law.eq.7) then
         call tab2io(nin,0,0,b(1),nb,nw)
         ne=nint(b(6))
         do ie=1,ne
            call tab2io(nin,0,0,b(1),nb,nw)
            en=b(2)
            nmu=nint(b(6))
            t0=0
            t1=0
            t0l=0
            t1l=0
            amul=0
            do imu=1,nmu
               l=1
               call tab1io(nin,0,0,b(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  if (l.gt.nbmax-10000) call error('fis6tab','storage',' ')
                  call moreio(nin,0,0,b(l),nb,nw)
                  l=l+nw
               enddo
               if (izp.ne.1) cycle
               amu=b(2)
               nr1=nint(b(5))
               np1=nint(b(6))
               s0=0
               s1=0
               do j=2,np1
                  x1=b(6+2*nr1+2*(j-1)-1)
                  x2=b(6+2*nr1+2*j-1)
                  if (x2.le.x1) cycle
                  fa=b(6+2*nr1+2*(j-1))
                  fb=b(6+2*nr1+2*j)
                  lw=nint(b(6+2*nr1))
                  do jr=nr1,1,-1
                     if (j.le.nint(b(5+2*jr))) lw=nint(b(6+2*jr))
                  enddo
                  do iq=1,ng8
                     y=(x1+x2)/2+(x2-x1)/2*g8x(iq)
                     call terp1(x1,fa,x2,fb,y,fx,lw)
                     s0=s0+g8w(iq)*(x2-x1)/2*fx
                     ! recoil at the laboratory cosine amu of
                     ! this table (the isotropic average d1fis was used)
                     ! (DLA, IAEA, Oct 2026)
                     er=(en-2*sqrt(en*max(y,zero))*amu+y)/awr
                     s1=s1+g8w(iq)*(x2-x1)/2*fx*df(max(er,zero),z,awr,z,awr)
                  enddo
               enddo
               if (imu.gt.1) then
                  t0=t0+(amu-amul)*(s0+t0l)/2
                  t1=t1+(amu-amul)*(s1+t1l)/2
               endif
               amul=amu
               t0l=s0
               t1l=s1
            enddo
            if (izp.eq.1.and.nf6.lt.nemax) then
               nf6=nf6+1
               ef6(nf6)=en
               df6(nf6)=0
               if (t0.gt.zero) df6(nf6)=t1/t0
            endif
         enddo
         if (izp.eq.1) done=1
      endif
   enddo
   deallocate(b)
   return
   end subroutine fis6tab

   real(kr) function d1fis(e,ep,awr,z,lct)
   !-------------------------------------------------------------------
   ! Damage of the fissioning nucleus (mass awr, charge z) recoiling
   ! from one neutron of energy ep, isotropic in the frame lct of the
   ! data (1 laboratory, otherwise centre of mass), 8-point Gauss rule.
   ! The Lindhard constants must be set with df(0,z,awr,z,awr).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   real(kr)::e,ep,awr,z
   integer::lct
   integer::iq
   real(kr)::er,v,u
   real(kr),parameter::zero=0
   d1fis=0
   v=sqrt(2*e)/(awr+1)
   u=sqrt(2*max(ep,zero))
   do iq=1,ng8
      if (lct.eq.1) then
         er=(e-2*sqrt(e*max(ep,zero))*g8x(iq)+ep)/awr
      else
         er=(awr*awr*v*v-2*awr*v*u*g8x(iq)+u*u)/(2*awr)
      endif
      d1fis=d1fis+g8w(iq)*df(max(er,zero),z,awr,z,awr)/2
   enddo
   return
   end function d1fis

   subroutine efrcut(emx)
   !-------------------------------------------------------------------
   ! Energy efrs above which the fission-product energy EFR of MT458
   ! does not decrease with e, and efrst=EFR(efrs).  Above efrs the
   ! lower limit of fission is EFR(efrs)-efrslp*(e-efrs) (see nheat).
   !   thermal constants (lfc=0, nply=0, or lfc=1 without EFR table):
   !     efrs=0;
   !   polynomial: first energy where it stops decreasing (steps of
   !     10 keV up to emx, the upper energy of the material);
   !   table: last point where it decreases (a rise inside the table,
   !     e.g. at the second-chance threshold, is kept).
   ! efrs=1e30 (no change) when EFR decreases over the whole range.
   ! (DLA, IAEA, 16 Oct 2026)
   !-------------------------------------------------------------------
   use util ! provides mess
   ! externals
   real(kr)::emx
   ! internals
   integer::i,n,nr,np,ib
   real(kr)::e,f,fp
   character(60)::strng1,strng2
   real(kr),parameter::step=1.e4_kr

   efrs=1.e30_kr
   efrst=0
   if ((lfc.eq.0.and.nply.eq.0).or.(lfc.eq.1.and.ifc1.eq.0)) then
      efrs=0
      efrst=c458(1)
   else if (lfc.eq.0) then
      fp=c458(1)
      n=nint(emx/step)+1
      do i=1,n
         e=i*step
         f=c458(1+nply*18)
         do ib=nply-1,0,-1
            f=f*e+c458(1+ib*18)
         enddo
         if (f.ge.fp) then
            efrs=(i-1)*step
            efrst=fp
            exit
         endif
         fp=f
      enddo
   else
      nr=nint(afr(5))
      np=nint(afr(6))
      ib=6+2*nr
      n=1
      do i=2,np
         if (afr(ib+2*i).lt.afr(ib+2*i-2)) n=i
      enddo
      if (n.lt.np) then
         efrs=afr(ib+2*n-1)
         efrst=afr(ib+2*n)
      endif
   endif
   if (efrs.eq.0) then
      write(strng1,'(''fission lower limit: EFR0-'',f4.2,''*e'')') efrslp
      strng2='(mt458 EFR constant; slope from Madland 2006)'
   else if (efrs.lt.1.e29_kr) then
      write(strng1,'(''fission lower limit: EFR of mt458 up to'',&
        &1p,e10.3,'' eV'')') efrs
      write(strng2,'(''above it'',1p,e10.3,''-'',0p,f4.2,&
        &''*(e-e*) eV (Madland 2006)'')') efrst,efrslp
   else
      strng1='fission lower limit: EFR of mt458 (decreasing with e)'
      strng2=' '
   endif
   call mess('hinit',strng1,strng2)
   return
   end subroutine efrcut

   real(kr) function fis6dm(e)
   !-------------------------------------------------------------------
   ! Damage per fission at incident energy e from the table of fis6tab
   ! (linear interpolation; constant outside the table).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   real(kr)::e
   integer::i
   fis6dm=0
   if (nf6.le.0) return
   if (e.le.ef6(1)) then
      fis6dm=df6(1)
   else if (e.ge.ef6(nf6)) then
      fis6dm=df6(nf6)
   else
      do i=2,nf6
         if (e.le.ef6(i)) then
            if (ef6(i).gt.ef6(i-1)) then
               fis6dm=df6(i-1)+(df6(i)-df6(i-1))*(e-ef6(i-1))/(ef6(i)-ef6(i-1))
            else
               fis6dm=df6(i)
            endif
            exit
         endif
      enddo
   endif
   return
   end function fis6dm

   subroutine tabdmn(e,d,z,awr,nu,a)
   !-------------------------------------------------------------------
   ! Damage energy for a tabulated File 5 spectrum of a reaction that
   ! emits nu neutrons and no charged particle ((n,n'), (n,2n), ...).
   ! Corrections to the former tabdam (removed (DLA, IAEA, 22 Dec 2026)):
   !  - the momenta of the nu neutrons are added incoherently:
   !    er=(e-2*sqrt(e*nu*ep)*mu+nu*ep)/ar, ar=awr+1-nu, whose mean
   !    is the exact isotropic value (e+nu*<ep>)/ar (tabdam used one
   !    neutron and the target mass awr);
   !  - the Lindhard constants are set for the residual (z,ar)
   !    (tabdam used whatever constants df had saved last);
   !  - the spectrum is integrated with its interpolation law (histogram
   !    or linear) and the result is normalized (tabdam used the
   !    trapezoidal rule without normalization); panels with the log
   !    laws 3-5 are divided into 16 sub-panels;
   !  - anisotropy of the emitted neutrons from File 4
   !    (anitab, anipz), see below; centre-of-mass (LCT=2)
   !    distributions converted to the laboratory with the Jacobian at
   !    fixed laboratory energy (anipz).
   ! (lcvx, all neutron-only reactions except fission): the
   ! recoil of the nu independent neutrons is computed exactly with the
   ! File 4 x File 5 distribution of one neutron (dirnod, cvcmp, cvdam)
   ! instead of the isotropic one-vector form of tdfn (|sum p| fixed at
   ! sqrt(nu) p) and the mean-energy File 4 factor; fission keeps the
   ! integration above with one neutron (nu=1, no File 4).
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::nu
   real(kr)::e,d,z,awr,a(*)
   ! internals
   integer::nr,np,ibase,i,ir,nbt,inn
   real(kr)::ar,xl,yl,fl,xh,yh,fh,sn,dum
   real(kr)::s1,sz,zl,zh,eri,era,p0
   real(kr)::xa,ya,fa,za,xb,yb,fb,zb
   integer::j,lw
   integer,parameter::nsub=16
   real(kr),parameter::zero=0
   ! exact path (DLA, IAEA, Oct 2026)
   integer::m,iq,nsb,nsv(16),iov(16)
   real(kr)::cz(cvmx),ct(cvmx),cw(cvmx),erm,x,y
   real(kr),dimension(4),parameter::q4x=(/&
      -.861136312e0_kr,-.339981044e0_kr,.339981044e0_kr,.861136312e0_kr/)
   real(kr),dimension(4),parameter::q4w=(/&
      .347854845e0_kr,.652145155e0_kr,.652145155e0_kr,.347854845e0_kr/)
   d=0
   s1=0
   sz=0
   zl=0
   zh=0
   ar=awr+1-nu
   if (nu.le.1.or.ar.lt.0.5_kr) ar=awr
   dum=df(zero,z,ar,z,awr)
   nr=nint(a(5))
   np=nint(a(6))
   ibase=6+2*nr
   ir=1
   nbt=nint(a(7))
   inn=nint(a(8))
   ! exact recoil of the nu independently emitted neutrons
   ! (lcvx, set by conbar for the neutron-only reactions other than
   ! fission): laboratory momentum nodes of one neutron (4-point Gauss
   ! rule in each panel of the spectrum with its interpolation law, the
   ! log laws on nsub linear sub-panels as below; directions from File
   ! 4 by dirnod), compressed by cvcmp and added nu times by cvdam.
   ! This replaces the isotropic one-vector form of tdfn and the File 4
   ! factor below, which are then not used. (DLA, IAEA, Oct 2026)
   if (lcvx.and.nu.le.16) then
      nfn=0
      do i=2,np
         xl=a(ibase+2*i-3)
         yl=a(ibase+2*i-2)
         xh=a(ibase+2*i-1)
         yh=a(ibase+2*i)
         do while (i.gt.nbt.and.ir.lt.nr)
            ir=ir+1
            nbt=nint(a(5+2*ir))
            inn=nint(a(6+2*ir))
         enddo
         if (xh.le.xl) cycle
         lw=inn
         nsb=1
         if (inn.ge.3) then
            nsb=nsub
            if ((lw.eq.4.or.lw.eq.5).and.(yl.le.zero.or.yh.le.zero)) lw=2
            if ((lw.eq.3.or.lw.eq.5).and.xl.le.zero) lw=2
         endif
         xa=xl
         ya=yl
         do j=1,nsb
            xb=xl+(xh-xl)*j/nsb
            if (inn.eq.1) then
               yb=yl
            else if (j.eq.nsb) then
               yb=yh
            else
               call terp1(xl,yl,xh,yh,xb,yb,lw)
            endif
            do iq=1,4
               x=(xa+xb)/2+(xb-xa)/2*q4x(iq)
               y=ya+(yb-ya)*(x-xa)/(xb-xa)
               call dirnod(e,x,awr,q4w(iq)*(xb-xa)/2*y)
            enddo
            xa=xb
            ya=yb
         enddo
      enddo
      call cvcmp(nfn,fnz,fnt,fnw,m,cz,ct,cw)
      if (m.gt.0) then
         do i=1,max(nu,1)
            nsv(i)=m
            iov(i)=0
         enddo
         call cvdam(max(nu,1),nsv,iov,cz,ct,cw,sqrt(2*e),z,ar,z,awr,d,erm)
      endif
      return
   endif
   xl=a(ibase+1)
   yl=a(ibase+2)
   fl=tdfn(e,xl,nu,z,ar,awr)
   if (n4e.gt.0) zl=anipz(e,xl,awr)
   sn=0
   do i=2,np
      xh=a(ibase+2*i-1)
      yh=a(ibase+2*i)
      fh=tdfn(e,xh,nu,z,ar,awr)
      if (n4e.gt.0) zh=anipz(e,xh,awr)
      do while (i.gt.nbt.and.ir.lt.nr)
         ir=ir+1
         nbt=nint(a(5+2*ir))
         inn=nint(a(6+2*ir))
      enddo
      if (inn.eq.1) then
         d=d+yl*(fl+fh)*(xh-xl)/2
         sn=sn+yl*(xh-xl)
         s1=s1+yl*(xl+xh)*(xh-xl)/2
         sz=sz+yl*(zl+zh)*(xh-xl)/2
      else if (inn.eq.2.or.xh.le.xl) then
         d=d+(yl*fl+yh*fh)*(xh-xl)/2
         sn=sn+(yl+yh)*(xh-xl)/2
         s1=s1+(yl*xl+yh*xh)*(xh-xl)/2
         sz=sz+(yl*zl+yh*zh)*(xh-xl)/2
      else
         ! log interpolation laws (3,4,5): the panel is divided into
         ! nsub sub-panels with values from the interpolation law
         lw=inn
         if ((lw.eq.4.or.lw.eq.5).and.(yl.le.zero.or.yh.le.zero)) lw=2
         if ((lw.eq.3.or.lw.eq.5).and.xl.le.zero) lw=2
         xa=xl
         ya=yl
         fa=fl
         za=zl
         do j=1,nsub
            xb=xl+(xh-xl)*j/nsub
            if (j.eq.nsub) then
               yb=yh
               fb=fh
               zb=zh
            else
               call terp1(xl,yl,xh,yh,xb,yb,lw)
               fb=tdfn(e,xb,nu,z,ar,awr)
               zb=0
               if (n4e.gt.0) zb=anipz(e,xb,awr)
            endif
            d=d+(ya*fa+yb*fb)*(xb-xa)/2
            sn=sn+(ya+yb)*(xb-xa)/2
            s1=s1+(ya*xa+yb*xb)*(xb-xa)/2
            sz=sz+(ya*za+yb*zb)*(xb-xa)/2
            xa=xb
            ya=yb
            fa=fb
            za=zb
         enddo
      endif
      xl=xh
      yl=yh
      fl=fh
      zl=zh
   enddo
   if (sn.gt.zero) then
      d=d/sn
   else
      d=0
   endif
   ! anisotropy of the emitted neutrons (File 4): the damage is scaled
   ! with the exact mean recoil energy of nu independent neutrons,
   !   <er> = [p0**2 - 2 p0 nu <pz> + 2 nu <ep> + nu (nu-1) <pz>**2]/(2 ar)
   ! relative to the isotropic mean (e + nu <ep>)/ar used above
   ! (<pz>: mean laboratory momentum along the beam per neutron).
   if (n4e.gt.0.and.d.gt.zero) then
      s1=s1/sn
      sz=sz/sn
      p0=sqrt(2*e)
      eri=(e+nu*s1)/ar
      era=(p0*p0-2*p0*nu*sz+2*nu*s1+nu*(nu-1)*sz*sz)/(2*ar)
      if (era.gt.zero.and.eri.gt.zero) then
         d=d*df(era,z,ar,z,awr)/df(eri,z,ar,z,awr)
      endif
   endif
   return
   end subroutine tabdmn

   real(kr) function tdfn(e,ep,nu,z,ar,awr)
   !-------------------------------------------------------------------
   ! Damage energy for incident energy e and one point ep of the
   ! neutron spectrum, averaged over mu with an 8-point Gauss rule,
   ! for nu neutrons and residual mass ar (df constants already set).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   ! externals
   integer::nu
   real(kr)::e,ep,z,ar,awr
   ! internals
   integer::iq
   real(kr)::er
   tdfn=0
   do iq=1,ng8
      er=(e-2*sqrt(e*nu*ep)*g8x(iq)+nu*ep)/ar
      if (er.lt.0) er=0
      tdfn=tdfn+g8w(iq)*df(er,z,ar,z,awr)/2
   enddo
   return
   end function tdfn

   subroutine oprkeep(mtd,idrv)
   !-------------------------------------------------------------------
   ! Keep the table of oprtab of this reaction (nrt, ert, rrt, het) for
   ! the second pass of the common grid (hpas2): it is built on the
   ! incident energies of the evaluation and does not depend on the
   ! grid.  Nothing is kept beyond nopmx tables (oprtab is then called
   ! again in the second pass).
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd,idrv
   ! internals
   integer::n
   real(kr),dimension(:),allocatable::tmp

   if (nopc.ge.nopmx) return
   n=3*nrt
   if (.not.allocated(topc)) allocate(topc(60000))
   if (ntopc+n.gt.size(topc)) then
      allocate(tmp(2*(ntopc+n)))
      tmp=0
      tmp(1:ntopc)=topc(1:ntopc)
      call move_alloc(tmp,topc)
   endif
   nopc=nopc+1
   mtopc(nopc)=mtd
   idopc(nopc)=idrv
   nropc(nopc)=nrt
   ioopc(nopc)=ntopc
   if (nrt.gt.0) then
      topc(ntopc+1:ntopc+nrt)=ert(1:nrt)
      topc(ntopc+nrt+1:ntopc+2*nrt)=rrt(1:nrt)
      topc(ntopc+2*nrt+1:ntopc+3*nrt)=het(1:nrt)
   endif
   ntopc=ntopc+n
   return
   end subroutine oprkeep

   subroutine oprback(mtd,idrv,lfnd)
   !-------------------------------------------------------------------
   ! Give back the table of oprtab kept for this reaction (oprkeep);
   ! lfnd is false when it was not kept.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd,idrv
   logical::lfnd
   ! internals
   integer::i,j

   lfnd=.false.
   do i=1,nopc
      if (mtopc(i).eq.mtd.and.idopc(i).eq.idrv) then
         nrt=nropc(i)
         j=ioopc(i)
         if (nrt.gt.0) then
            ert(1:nrt)=topc(j+1:j+nrt)
            rrt(1:nrt)=topc(j+nrt+1:j+2*nrt)
            het(1:nrt)=topc(j+2*nrt+1:j+3*nrt)
         endif
         lfnd=.true.
         return
      endif
   enddo
   return
   end subroutine oprback

   subroutine rpopen(mtd)
   !-------------------------------------------------------------------
   ! Start of the values of a reaction that do not depend on the grid
   ! (damage of the tables of File 5, conbar): kept in the first pass
   ! of the common grid (rpput) and given back in the second (rpget),
   ! in the order they were computed.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd
   ! internals
   integer::i
   real(kr),parameter::zero=0

   krpc=0
   if (tolgr.le.zero) return
   if (lpas2) then
      do i=1,nrpc
         if (mtrpc(i).eq.mtd) then
            irpc=i
            jrpc=0
            krpc=2
            return
         endif
      enddo
   else if (nrpc.lt.nrpmx) then
      nrpc=nrpc+1
      mtrpc(nrpc)=mtd
      iorpc(nrpc)=ntrpc
      nvrpc(nrpc)=0
      irpc=nrpc
      krpc=1
   endif
   return
   end subroutine rpopen

   subroutine rpget(x,y,lhave)
   !-------------------------------------------------------------------
   ! Second pass: the value y kept for the table of incident energy x.
   ! lhave is false, and the caller computes it, when nothing was
   ! kept or the energy is not the one kept in that place.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::x,y
   logical::lhave
   ! internals
   integer::j

   lhave=.false.
   if (krpc.ne.2) return
   if (jrpc.ge.nvrpc(irpc)) then
      krpc=0
      return
   endif
   j=iorpc(irpc)+2*jrpc
   if (trpc(j+1).ne.x) then
      krpc=0
      return
   endif
   y=trpc(j+2)
   jrpc=jrpc+1
   lhave=.true.
   return
   end subroutine rpget

   subroutine rpput(x,y)
   !-------------------------------------------------------------------
   ! First pass: keep the value y of the table of incident energy x.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::x,y
   ! internals
   real(kr),dimension(:),allocatable::tmp

   if (krpc.ne.1) return
   if (.not.allocated(trpc)) allocate(trpc(20000))
   if (ntrpc+2.gt.size(trpc)) then
      allocate(tmp(2*(ntrpc+2)))
      tmp=0
      tmp(1:ntrpc)=trpc(1:ntrpc)
      call move_alloc(tmp,trpc)
   endif
   trpc(ntrpc+1)=x
   trpc(ntrpc+2)=y
   ntrpc=ntrpc+2
   nvrpc(irpc)=nvrpc(irpc)+1
   return
   end subroutine rpput

   subroutine oprtab(nin,matd,mtd,za,awr,lct,nk,idrv)
   !-------------------------------------------------------------------
   ! Correction of the one-particle recoil (OPR) of sixbar for File 6
   ! reactions without residual (or with the residual removed by
   ! mtrec) that emit several particles: (n,2n), (n,np), (n,na), ...
   ! sixbar computes the recoil from one particle only (subsection
   ! idrv) and the residual mass awr+1-awp.  Here the exact mean
   ! recoil energy of independent emission of all particles k, with
   ! yields y_k, is computed in the laboratory from the moments
   ! <p mu>_k and <p**2>_k of their File 6 distributions (LAW=1):
   !   <er> = [p0**2 - 2 p0 S1 + S2 + S1**2 - Sq]/(2 Ar)
   !   S1=sum y_k <p mu>_k, Sq=sum y_k <p mu>_k**2, S2=sum y_k <p**2>_k
   !   Ar=awr+1-sum y_k awp_k, Zr=Z-sum y_k z_k, p0=sqrt(2 e)
   ! and the OPR damage is multiplied by
   !   r(e) = df(<er>;Zr,Ar)/df(<er>_1;Z1,A1)
   ! with <er>_1 the same expression for the particle idrv alone.
   ! The moments are integrated in the frame of the data (no Jacobian
   ! is needed) and transformed to the laboratory exactly:
   !   <p mu>_lab = <p mu>_cm + m V,  <p**2>_lab = <p**2>_cm + 2 m V
   !   <p mu>_cm + m**2 V**2,  V = sqrt(2 e)/(awr+1),
   ! for the frames used by sixbar (centre of mass unless LCT=1, or
   ! LCT=3 for particles heavier than alpha).
   ! 8-point Gauss rule in each outgoing-energy panel with
   ! the LEP law for the distribution and its angular parameters
   ! (Legendre f1, Kalbach r with a from the systematics with incident
   ! neutron, as in sixbar; tabulated angular distributions LANG=11-15
   ! included); yields and moments are interpolated in incident energy
   ! with the laws of the data (unit-base laws 21-25 as 1-5).
   ! The table (ert,rrt) is built on the incident energies of the
   ! subsection idrv; nrt=0 (no correction) if a particle is not
   ! given with LAW=1.  The tape is repositioned after the HEAD record.
   ! exact recoil of the independently emitted particles.
   ! The factor above corrects only the mean recoil energy; since D is
   ! concave it overestimated the damage (+0.1 to +2% per reaction,
   ! e.g. JENDL-5 Fe-56 (n,2n) +1.2% at 14 MeV, +2.0% at 20 MeV).  Now
   ! the laboratory momentum distribution of each particle at each of
   ! its incident energies is represented by nodes (pz, pt, weight):
   ! LAW=1 (l1nod: discrete lines and 4-point Gauss points of each
   ! panel with the LEP law, 64 cosines or the panels of a tabulated
   ! angular distribution, frame as above), LAW=7 (trapezoidal rule in
   ! mu as getsix, 4-point Gauss in e'), LAW=6 (phase space at e),
   ! compressed by cvcmp (moments kept).  At each energy of the table
   ! (getnod: stored table, or the two tables around e mixed with the
   ! weight of the incident-energy law) the mean damage of the residual
   ! (Zr, Ar) after all emissions, dN, and the one-particle damage of
   ! the driving particle, d1, are computed with the same nodes
   ! (cvdam) and rrt=dN/d1; the one-particle damage of sixbar times rrt
   ! is the exact damage for independent emission (the quadrature of
   ! sixbar and of the nodes cancels to first order).  The mean-energy
   ! factor is kept, with a message, at energies with non-integer
   ! yields or more than nvmax particles.
   ! (DLA, IAEA, 5 Oct 2026)
   !-------------------------------------------------------------------
   use endf
   use util ! provides error,mess
   use mathm ! provides legndr
   ! externals
   integer::nin,matd,mtd,lct,nk,idrv
   real(kr)::za,awr
   ! internals
   ! nem 400 -> 2000 (DLA, IAEA, 5 Nov 2026)
   integer,parameter::npm=12,nem=2000,nym=500,nrm=20
   integer::np,ip,ik,nb,nw,l,law,lang,lep,ne,ie,nd,na,nep,ncyc,i,j
   integer::izap,izat,nr,ny(npm),nein(npm),ipd,ok,nmu,imu,k,iq,ir,lw
   integer::nry(npm),nby(npm,nrm),iny(npm,nrm),lwe(npm,nem)
   integer::nr2,nbt2(nrm),int2(nrm),lfr
   real(kr)::zp(npm),ap(npm),yx(npm,nym),yy(npm,nym)
   real(kr)::ein(npm,nem),pmu(npm,nem),p2(npm,nem)
   real(kr)::en,ep,f,x,s0,s1,sm,mub,aa,vcm,pm,emean,am
   real(kr)::e,p0,y,ssum1,sq,s2,ar,zr,er,er1,a1,z1,d1,dn,zt,dum,hd(6)
   real(kr)::x1,x2,fa,fb,ga,gb,g,fx,aga
   ! LAW=6 (phase space) and LAW=7 (laboratory) particles (DLA, IAEA, Oct 2026)
   logical::l6(npm)
   real(kr)::aps6(npm),u,ul,f0,f1,fp,f0l,f1l,fpl
   integer::nps6(npm),nle,jl
   real(kr)::elist6(nem)
   real(kr),allocatable::b(:)
   ! exact recoil of the independently emitted particles (DLA, IAEA, Oct 2026)
   integer,parameter::nvmax=8
   integer::nodo(npm,nem),nodn(npm,nem),nnod,nmult(npm),nv,nsv(nvmax)
   integer::iov(nvmax),mn,nwk,io1,n1,nfbk,n7c,n7p,nexa,jj
   logical::lex
   real(kr),dimension(:),allocatable::ndz,ndt,ndw,r7x,r7w,p7x,p7w
   real(kr)::wkz(npm*cvmx),wkt(npm*cvmx),wkw(npm*cvmx)
   real(kr)::cnz(cvmx),cnt(cvmx),cnw(cvmx),pleg(65,64)
   real(kr)::dex,d1x,erm,arx,zrx
   character(60)::strng
   integer,parameter::nbmax=400000
   ! truncation warnings (DLA, IAEA, 5 Nov 2026)
   character(60)::strt
   logical::lnemw
   real(kr),parameter::zero=0
   real(kr),dimension(4),parameter::q4x=(/&
      -.861136312e0_kr,-.339981044e0_kr,.339981044e0_kr,.861136312e0_kr/)
   real(kr),dimension(4),parameter::q4w=(/&
      .347854845e0_kr,.652145155e0_kr,.652145155e0_kr,.347854845e0_kr/)
   nrt=0
   allocate(b(nbmax))
   izat=nint(za)
   zt=int(za/1000)
   lnemw=.false.
   np=0
   ipd=0
   ok=1
   nnod=0
   nexa=0
   nfbk=0
   n7c=0
   n7p=0
   nodn=0
   nodo=0
   allocate(ndz(20000),ndt(20000),ndw(20000))
   allocate(r7x(1000),r7w(1000),p7x(1000),p7w(1000))
   do iq=1,64
      call legndr(g64x(iq),pleg(1,iq),64)
   enddo
   do ik=1,nk
      l=1
      call tab1io(nin,0,0,b(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         call moreio(nin,0,0,b(l),nb,nw)
         l=l+nw
      enddo
      izap=nint(b(1))
      law=nint(b(4))
      nr=nint(b(5))
      i=0
      if (izap.gt.0.and.izap.le.2004.and.np.ge.npm) then
         write(strt,'(''mt'',i3,'' zap'',i5,'': more than'',i3,&
           &'' light particles'')') mtd,izap,npm
         call mess('oprtab',strt,'subsection ignored (npm)')
      endif
      if (izap.gt.0.and.izap.le.2004.and.np.lt.npm) then
         np=np+1
         i=np
         if (ik.eq.idrv) ipd=np
         zp(np)=int(izap/1000)
         ap(np)=b(2)
         if (nint(b(6)).gt.nym) then
            write(strt,'(''mt'',i3,'' zap'',i5,'': yield of'',i6,&
              &'' points >'',i6)') mtd,izap,nint(b(6)),nym
            call mess('oprtab',strt,'yield truncated (nym)')
         endif
         if (nr.gt.nrm) then
            write(strt,'(''mt'',i3,'' zap'',i5,'': yield nr'',i5,&
              &'' >'',i4)') mtd,izap,nr,nrm
            call mess('oprtab',strt,'interpolation regions truncated (nrm)')
         endif
         ny(np)=min(nint(b(6)),nym)
         nry(np)=min(nr,nrm)
         do j=1,nry(np)
            nby(np,j)=nint(b(5+2*j))
            iny(np,j)=nint(b(6+2*j))
         enddo
         do j=1,ny(np)
            yx(np,j)=b(6+2*nr+2*j-1)
            yy(np,j)=b(6+2*nr+2*j)
         enddo
         nein(np)=0
         l6(np)=.false.
         ! LAW=6 and LAW=7 are also used (moments below) (DLA, IAEA, Oct 2026)
         if (law.ne.1.and.law.ne.6.and.law.ne.7) ok=0
      endif
      if (law.eq.1.or.law.eq.2.or.law.eq.5) then
         call tab2io(nin,0,0,b(1),nb,nw)
         lang=nint(b(3))
         lep=nint(b(4))
         ne=nint(b(6))
         if (nint(b(5)).gt.nrm) then
            write(strt,'(''mt'',i3,'' law'',i2,'': tab2 nr'',i5,'' >'',&
              &i4)') mtd,law,nint(b(5)),nrm
            call mess('oprtab',strt,'interpolation regions truncated (nrm)')
         endif
         nr2=min(nint(b(5)),nrm)
         do j=1,nr2
            nbt2(j)=nint(b(5+2*j))
            int2(j)=nint(b(6+2*j))
         enddo
         do ie=1,ne
            l=1
            call listio(nin,0,0,b(l),nb,nw)
            l=l+nw
            do while (nb.ne.0)
               if (l.gt.nbmax-10000) call error('oprtab','storage',' ')
               call moreio(nin,0,0,b(l),nb,nw)
               l=l+nw
            enddo
            if (i.gt.0.and.nein(max(i,1)).ge.nem.and..not.lnemw) then
               write(strt,'(''mt'',i3,'': more than'',i6,&
                 &'' incident energies'')') mtd,nem
               call mess('oprtab',strt,'energies above ignored (nem)')
               lnemw=.true.
            endif
            if (i.gt.0.and.law.eq.1.and.nein(max(i,1)).lt.nem) then
               call mrkenr(ik,b(2))
               en=b(2)
               nd=nint(b(3))
               na=nint(b(4))
               nep=nint(b(6))
               ncyc=na+2
               am=ap(i)
               s0=0
               s1=0
               sm=0
               ! discrete lines (delta functions)
               do j=1,min(nd,nep)
                  ep=b(6+ncyc*(j-1)+1)
                  f=b(6+ncyc*(j-1)+2)
                  s0=s0+f
                  s1=s1+f*ep
                  sm=sm+gmu(f,angpar(j),ep,akg(j))*sqrt(2*am*ep)
               enddo
               ! continuum panels, 8-point Gauss rule with the LEP law
               do j=nd+2,nep
                  x1=b(6+ncyc*(j-2)+1)
                  x2=b(6+ncyc*(j-1)+1)
                  if (x2.le.x1) cycle
                  fa=b(6+ncyc*(j-2)+2)
                  fb=b(6+ncyc*(j-1)+2)
                  do iq=1,ng8
                     x=(x1+x2)/2+(x2-x1)/2*g8x(iq)
                     ! distribution and angular parameter interpolated
                     ! separately with the LEP law, as in h6ddx
                     ga=angpar(j-1)
                     aga=akg(j-1)
                     if (lep.eq.1) then
                        fx=fa
                        g=ga
                     else
                        gb=angpar(j)
                        fx=fa+(fb-fa)*(x-x1)/(x2-x1)
                        g=ga+(gb-ga)*(x-x1)/(x2-x1)
                        if (aga.ge.zero) aga=aga+(akg(j)-aga)*(x-x1)/(x2-x1)
                     endif
                     g=gmu(fx,g,x,aga)
                     s0=s0+g8w(iq)*(x2-x1)/2*fx
                     s1=s1+g8w(iq)*(x2-x1)/2*fx*x
                     sm=sm+g8w(iq)*(x2-x1)/2*g*sqrt(2*am*x)
                  enddo
               enddo
               if (s0.gt.zero) then
                  nein(i)=nein(i)+1
                  k=nein(i)
                  ein(i,k)=en
                  ! momentum nodes of this table (DLA, IAEA, Oct 2026)
                  call l1nod(i)
                  call stonod(i,k)
                  ! incident-energy interpolation law to the next point
                  lw=int2(nr2)
                  do j=nr2,1,-1
                     if (ie+1.le.nbt2(j)) lw=int2(j)
                  enddo
                  if (lw.gt.20) lw=lw-20
                  lwe(i,k)=lw
                  emean=s1/s0
                  pmu(i,k)=sm/s0
                  p2(i,k)=2*am*emean
                  ! frame of the data as in sixbar: laboratory for LCT=1
                  ! and for heavy particles with LCT=3; otherwise CM
                  lfr=2
                  if (lct.eq.1.or.(lct.eq.3.and.izap.gt.2004)) lfr=1
                  if (lfr.eq.2) then
                     vcm=sqrt(2*en)/(awr+1)
                     p2(i,k)=p2(i,k)+2*am*vcm*pmu(i,k)+am*am*vcm*vcm
                     pmu(i,k)=pmu(i,k)+am*vcm
                  endif
               endif
            endif
         enddo
      else if (law.eq.6) then
         ! n-body phase space, isotropic in the cm system;
         ! the laboratory moments are analytic (see mint):
         !   <e'>cm = emax/(npsx-1), emax=(apsx-a)/apsx*(awr e/(awr+1)+q)
         !   <p mu>lab = a V, <p**2>lab = 2 a (<e'>cm + a e/(awr+1)**2)
         ! (DLA, IAEA, Oct 2026)
         call contio(nin,0,0,b(1),nb,nw)
         if (i.gt.0) then
            l6(i)=.true.
            aps6(i)=b(1)
            nps6(i)=nint(b(6))
         endif
      else if (law.eq.7) then
         ! laboratory angle-energy law; for each incident
         ! energy the moments of f(mu,e') are integrated over e' (each
         ! TAB1 with its law, 4-point Gauss for linear panels) and over
         ! mu with the trapezoidal rule (as getsix); no frame change
         ! (DLA, IAEA, Oct 2026)
         call tab2io(nin,0,0,b(1),nb,nw)
         ne=nint(b(6))
         if (nint(b(5)).gt.nrm) then
            write(strt,'(''mt'',i3,'' law'',i2,'': tab2 nr'',i5,'' >'',&
              &i4)') mtd,law,nint(b(5)),nrm
            call mess('oprtab',strt,'interpolation regions truncated (nrm)')
         endif
         nr2=min(nint(b(5)),nrm)
         do j=1,nr2
            nbt2(j)=nint(b(5+2*j))
            int2(j)=nint(b(6+2*j))
         enddo
         do ie=1,ne
            call tab2io(nin,0,0,b(1),nb,nw)
            call mrkenr(ik,b(2))
            en=b(2)
            nmu=nint(b(6))
            ! momentum nodes (trapezoidal rule in mu) (DLA, IAEA, Oct 2026)
            nfn=0
            n7p=0
            s0=0
            s1=0
            sm=0
            ul=0
            f0l=0
            f1l=0
            fpl=0
            do imu=1,nmu
               l=1
               call tab1io(nin,0,0,b(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  if (l.gt.nbmax-10000) call error('oprtab','storage',' ')
                  call moreio(nin,0,0,b(l),nb,nw)
                  l=l+nw
               enddo
               if (i.gt.0) then
                  u=b(2)
                  call e7mom(ap(i),f0,f1,fp)
                  ! nodes of this mu and of the previous one
                  ! with half of the mu interval each (DLA, IAEA, Oct 2026)
                  call r7row(n7c)
                  if (imu.gt.1) then
                     do jj=1,n7p
                        call addnod(p7x(jj),ul,(u-ul)/2*p7w(jj),ap(i),zero)
                     enddo
                     do jj=1,n7c
                        call addnod(r7x(jj),u,(u-ul)/2*r7w(jj),ap(i),zero)
                     enddo
                  endif
                  if (size(p7x).lt.n7c) then
                     deallocate(p7x,p7w)
                     allocate(p7x(n7c),p7w(n7c))
                  endif
                  if (n7c.gt.0) then
                     p7x(1:n7c)=r7x(1:n7c)
                     p7w(1:n7c)=r7w(1:n7c)
                  endif
                  n7p=n7c
                  if (imu.gt.1) then
                     s0=s0+(u-ul)*(f0+f0l)/2
                     s1=s1+(u-ul)*(f1+f1l)/2
                     sm=sm+(u-ul)*(u*fp+ul*fpl)/2
                  endif
                  ul=u
                  f0l=f0
                  f1l=f1
                  fpl=fp
               endif
            enddo
            if (i.gt.0.and.nein(max(i,1)).ge.nem.and..not.lnemw) then
               write(strt,'(''mt'',i3,'': more than'',i6,&
                 &'' incident energies'')') mtd,nem
               call mess('oprtab',strt,'energies above ignored (nem)')
               lnemw=.true.
            endif
            if (i.gt.0.and.s0.gt.zero.and.nein(max(i,1)).lt.nem) then
               nein(i)=nein(i)+1
               k=nein(i)
               ein(i,k)=en
               lw=int2(nr2)
               do j=nr2,1,-1
                  if (ie+1.le.nbt2(j)) lw=int2(j)
               enddo
               if (lw.gt.20) lw=lw-20
               lwe(i,k)=lw
               pmu(i,k)=sm/s0
               p2(i,k)=2*ap(i)*s1/s0
               ! momentum nodes of this table (DLA, IAEA, Oct 2026)
               call stonod(i,k)
            endif
         enddo
      else if (law.lt.0) then
         ok=0
      endif
   enddo
   ! table on the incident energies of the driving particle
   if (ok.eq.1.and.ipd.gt.0) then
      ! a LAW=6 driving particle has no table of incident
      ! energies; the energies of its yield are used (DLA, IAEA, Oct 2026)
      if (l6(ipd)) then
         ! geometric grid (ratio 1.02 or larger to fit nem points) from
         ! the first energy with nonzero yield to the last yield energy
         x1=yx(ipd,1)
         do jl=1,ny(ipd)
            if (yy(ipd,jl).gt.zero) then
               x1=yx(ipd,max(jl-1,1))
               exit
            endif
         enddo
         x2=yx(ipd,ny(ipd))
         if (x1.le.zero) x1=x2/1.e6_kr
         f=max(1.02_kr,(x2/x1)**(1/real(nem-1,kr)))
         nle=1
         elist6(1)=x1
         do while (elist6(nle)*f.lt.x2.and.nle.lt.nem-1)
            nle=nle+1
            elist6(nle)=elist6(nle-1)*f
         enddo
         nle=nle+1
         elist6(nle)=x2
      else
         nle=nein(ipd)
         do jl=1,min(nle,nem)
            elist6(jl)=ein(ipd,jl)
         enddo
      endif
      do ie=1,min(nle,nrmax)
         e=elist6(ie)
         if (e.le.zero) cycle
         p0=sqrt(2*e)
         ssum1=0
         sq=0
         s2=0
         ar=awr+1
         zr=zt
         do i=1,np
            y=yint(i,e)
            if (nein(i).eq.0.and..not.l6(i)) cycle
            call mint(i,e,pm,emean)
            ssum1=ssum1+y*pm
            sq=sq+y*pm*pm
            s2=s2+y*emean
            ar=ar-y*ap(i)
            zr=zr-y*zp(i)
         enddo
         call mint(ipd,e,pm,emean)
         a1=awr+1-ap(ipd)
         z1=zt-zp(ipd)
         er1=(p0*p0-2*p0*pm+emean)/(2*a1)
         er=(p0*p0-2*p0*ssum1+s2+ssum1*ssum1-sq)/(2*ar)
         nrt=nrt+1
         ert(nrt)=e
         rrt(nrt)=1
         ! mean recoil energy of all the particles over that of the
         ! driving particle alone (DLA, IAEA, 18 Dec 2026)
         het(nrt)=1
         if (ar.gt.0.5_kr.and.er.gt.zero.and.er1.gt.zero) het(nrt)=er/er1
         if (ar.gt.0.5_kr.and.zr.gt.0.5_kr.and.er.gt.zero.and.er1.gt.zero) then
            dum=df(zero,zr,ar,zt,awr)
            dn=df(er,zr,ar,zt,awr)
            dum=df(zero,z1,a1,zt,awr)
            d1=df(er1,z1,a1,zt,awr)
            if (d1.gt.zero) rrt(nrt)=dn/d1
         endif
         ! exact recoil of the independent particles (DLA, IAEA, Oct 2026)
         call exrec(e,p0,a1,z1)
      enddo
      if (nfbk.gt.0) then
         write(strng,'(''mt'',i3,'': exact recoil at'',i5,'' of'',i5,&
           &'' energies'')') mtd,nexa,nexa+nfbk
         call mess('oprtab',strng,&
           'mean-energy factor used at the others (yields)')
      endif
   endif
   deallocate(b)
   deallocate(ndz,ndt,ndw,r7x,r7w,p7x,p7w)
   ! reposition the tape after the HEAD record of the section
   call findf(matd,6,mtd,nin)
   call contio(nin,0,0,hd,nb,nw)
   return
   contains
      subroutine stonod(ip,kk)
      ! compress the fine nodes of particle ip at its
      ! incident energy kk (cvcmp) and store them (ndz,ndt,ndw)
      ! (DLA, IAEA, Oct 2026)
      integer::ip,kk,mm,nn
      real(kr),dimension(:),allocatable::tmp
      call cvcmp(nfn,fnz,fnt,fnw,mm,cnz,cnt,cnw)
      if (nnod+mm.gt.size(ndz)) then
         nn=max(2*size(ndz),nnod+mm)
         allocate(tmp(nn))
         tmp(1:nnod)=ndz(1:nnod)
         call move_alloc(tmp,ndz)
         allocate(tmp(nn))
         tmp(1:nnod)=ndt(1:nnod)
         call move_alloc(tmp,ndt)
         allocate(tmp(nn))
         tmp(1:nnod)=ndw(1:nnod)
         call move_alloc(tmp,ndw)
      endif
      nodo(ip,kk)=nnod
      nodn(ip,kk)=mm
      if (mm.gt.0) then
         ndz(nnod+1:nnod+mm)=cnz(1:mm)
         ndt(nnod+1:nnod+mm)=cnt(1:mm)
         ndw(nnod+1:nnod+mm)=cnw(1:mm)
      endif
      nnod=nnod+mm
      end subroutine stonod
      subroutine addnod(xx,mu,ww,amp,vv)
      ! node of a particle of mass amp with energy xx and
      ! cosine mu in the frame of the data, moving with velocity vv
      ! along the beam (cm velocity, or 0 for laboratory data)
      ! (DLA, IAEA, Oct 2026)
      real(kr)::xx,mu,ww,amp,vv,uu
      uu=sqrt(2*max(xx,zero)/amp)
      call fnadd(amp*(vv+uu*mu),amp*uu*sqrt(max(1-mu*mu,zero)),ww)
      end subroutine addnod
      subroutine l1nod(ip)
      ! fine laboratory momentum nodes (fnadd) of the LAW=1
      ! table in b for particle ip: the discrete lines and the 4-point
      ! Gauss points of each continuum panel (as the moments above),
      ! each with its angular distribution (angn).  Frame as above.
      ! (DLA, IAEA, Oct 2026)
      integer::ip,jj,iqq
      real(kr)::amp,vv,xa,xb,xx,tt,wq
      nfn=0
      amp=ap(ip)
      vv=0
      if (.not.(lct.eq.1.or.(lct.eq.3.and.izap.gt.2004)))&
        vv=sqrt(2*en)/(awr+1)
      do jj=1,min(nd,nep)
         call angn(jj,0,zero,abs(b(6+ncyc*(jj-1)+1)),1.e0_kr,amp,vv)
      enddo
      do jj=nd+2,nep
         xa=b(6+ncyc*(jj-2)+1)
         xb=b(6+ncyc*(jj-1)+1)
         if (xb.le.xa) cycle
         do iqq=1,4
            xx=(xa+xb)/2+(xb-xa)/2*q4x(iqq)
            tt=(xx-xa)/(xb-xa)
            wq=q4w(iqq)*(xb-xa)/2
            if (lep.eq.1) then
               call angn(jj-1,0,zero,xx,wq,amp,vv)
            else
               call angn(jj-1,jj,tt,xx,wq,amp,vv)
            endif
         enddo
      enddo
      end subroutine l1nod
      subroutine angn(j1,j2,tt,xx,wq,amp,vv)
      ! nodes at the secondary energy xx with the
      ! distribution of point j1 (j2=0) or interpolated linearly
      ! between the points j1 and j2 (fraction tt of j2), weight wq:
      ! Legendre (LANG=1) and Kalbach (LANG=2, a from bacha as in
      ! h6ddx) at the 64 cosines of g64x; tabulated (LANG=11-15,
      ! histogram or linear in mu, log laws as linear) with a 4-point
      ! Gauss rule in each mu panel, normalized, times f0.  Negative
      ! values are set to zero (fnadd). (DLA, IAEA, Oct 2026)
      integer::j1,j2,iqq,il,lt,nmp,ia,kt,lb1,lb2,jt
      real(kr)::tt,xx,wq,amp,vv,f0v,dens,c,rr,aak,mu,u1,u2,v1,v2
      real(kr)::sn,pv,wt1
      lb1=6+ncyc*(j1-1)
      lb2=0
      if (j2.gt.0) lb2=6+ncyc*(j2-1)
      f0v=b(lb1+2)
      if (j2.gt.0) f0v=(1-tt)*b(lb1+2)+tt*b(lb2+2)
      if (lang.eq.1) then
         do iqq=1,64
            dens=f0v/2
            do il=1,min(na,64)
               c=b(lb1+2+il)
               if (j2.gt.0) c=(1-tt)*b(lb1+2+il)+tt*b(lb2+2+il)
               dens=dens+(2*il+1)*c*pleg(il+1,iqq)/2
            enddo
            call addnod(xx,g64x(iqq),wq*g64w(iqq)*dens,amp,vv)
         enddo
      else if (lang.eq.2) then
         rr=0
         if (na.ge.1) then
            rr=b(lb1+3)
            if (j2.gt.0) rr=(1-tt)*b(lb1+3)+tt*b(lb2+3)
         endif
         ! slope a given in the file (NA=2) (DLA, IAEA, 22 Dec 2026)
         if (na.ge.2) then
            aak=b(lb1+4)
            if (j2.gt.0) aak=(1-tt)*b(lb1+4)+tt*b(lb2+4)
         else
            aak=bacha(1,izap,izat,en,xx)
         endif
         do iqq=1,64
            mu=g64x(iqq)
            if (aak.gt.1.e-6_kr) then
               dens=f0v*aak*(cosh(aak*mu)+rr*sinh(aak*mu))/(2*sinh(aak))
            else
               dens=f0v/2
            endif
            call addnod(xx,mu,wq*g64w(iqq)*dens,amp,vv)
         enddo
      else if (lang.ge.11.and.lang.le.15) then
         lt=lang-10
         nmp=na/2
         do kt=1,2
            if (kt.eq.1) then
               jt=lb1
               wt1=1
               if (j2.gt.0) wt1=1-tt
            else
               if (j2.eq.0) exit
               jt=lb2
               wt1=tt
            endif
            if (wt1.le.zero) cycle
            sn=0
            do ia=1,nmp-1
               u1=b(jt+2+2*ia-1)
               v1=b(jt+2+2*ia)
               u2=b(jt+2+2*ia+1)
               v2=b(jt+2+2*ia+2)
               if (u2.le.u1) cycle
               if (lt.eq.1) then
                  sn=sn+v1*(u2-u1)
               else
                  sn=sn+(v1+v2)*(u2-u1)/2
               endif
            enddo
            if (sn.le.zero) cycle
            do ia=1,nmp-1
               u1=b(jt+2+2*ia-1)
               v1=b(jt+2+2*ia)
               u2=b(jt+2+2*ia+1)
               v2=b(jt+2+2*ia+2)
               if (u2.le.u1) cycle
               do iqq=1,4
                  mu=(u1+u2)/2+(u2-u1)/2*q4x(iqq)
                  pv=v1
                  if (lt.ne.1) pv=v1+(v2-v1)*(mu-u1)/(u2-u1)
                  call addnod(xx,mu,wq*f0v*wt1*pv/sn*q4w(iqq)*(u2-u1)/2,&
                    amp,vv)
               enddo
            enddo
         enddo
      endif
      end subroutine angn
      subroutine r7row(n7)
      ! 4-point Gauss nodes (e', weight) of the LAW=7 TAB1
      ! in b (histogram panels exact, other laws on the linear form, as
      ! e7mom) in r7x, r7w (DLA, IAEA, Oct 2026)
      integer::n7,nr7,np7,ib7,jp,ir7,int7,iq7
      real(kr)::xa,xb,ya,yb,xm,ym,dx
      n7=0
      nr7=nint(b(5))
      np7=nint(b(6))
      if (size(r7x).lt.4*np7) then
         deallocate(r7x,r7w)
         allocate(r7x(4*np7),r7w(4*np7))
      endif
      ib7=6+2*nr7
      ir7=1
      do jp=2,np7
         xa=b(ib7+2*jp-3)
         ya=b(ib7+2*jp-2)
         xb=b(ib7+2*jp-1)
         yb=b(ib7+2*jp)
         do while (jp.gt.nint(b(5+2*ir7)).and.ir7.lt.nr7)
            ir7=ir7+1
         enddo
         int7=nint(b(6+2*ir7))
         dx=xb-xa
         if (dx.le.zero) cycle
         if (xa.lt.zero) xa=0
         do iq7=1,4
            xm=(xa+xb)/2+(xb-xa)/2*q4x(iq7)
            ym=ya
            if (int7.ne.1) ym=ya+(yb-ya)*(xm-xa)/(xb-xa)
            n7=n7+1
            r7x(n7)=xm
            r7w(n7)=q4w(iq7)*(xb-xa)/2*ym
         enddo
      enddo
      end subroutine r7row
      subroutine l6nod(ip,ee)
      ! LAW=6 nodes at the incident energy ee: phase space
      ! f(e') = sqrt(e') (emax-e')**(3n/2-4), isotropic in the cm,
      ! 64 x 64 Gauss points, emax as in mint (n<3: e'=emax)
      ! (DLA, IAEA, Oct 2026)
      integer::ip,i1,i2
      real(kr)::ee,vc,emx,pw,xx,fx
      nfn=0
      vc=sqrt(2*ee)/(awr+1)
      emx=0
      if (aps6(ip).gt.ap(ip).and.nps6(ip).gt.1)&
        emx=(aps6(ip)-ap(ip))/aps6(ip)*(awr*ee/(awr+1)+q)
      if (emx.le.zero) then
         call fnadd(ap(ip)*vc,zero,1.e0_kr)
         return
      endif
      if (nps6(ip).lt.3) then
         do i2=1,64
            call addnod(emx,g64x(i2),g64w(i2)/2,ap(ip),vc)
         enddo
         return
      endif
      pw=1.5e0_kr*nps6(ip)-4
      do i1=1,64
         xx=emx*(1+g64x(i1))/2
         fx=sqrt(xx)*(emx-xx)**pw*g64w(i1)*emx/2
         do i2=1,64
            call addnod(xx,g64x(i2),fx*g64w(i2)/2,ap(ip),vc)
         enddo
      enddo
      end subroutine l6nod
      subroutine getnod(ip,ee,m)
      ! compressed nodes (cnz,cnt,cnw; m nodes) of particle
      ! ip at the incident energy ee: LAW=6 computed at ee; otherwise
      ! the stored table at ee, or the two tables around ee mixed with
      ! the weight of the incident-energy law (law 1: lower table; 2,4:
      ! linear; 3,5: linear in ln e) and compressed again.  Outside the
      ! table the first or the last table is used (as mint).
      ! (DLA, IAEA, Oct 2026)
      integer::ip,m,jj,ka,kb,lw
      real(kr)::ee,tt
      m=0
      if (l6(ip)) then
         call l6nod(ip,ee)
         call cvcmp(nfn,fnz,fnt,fnw,m,cnz,cnt,cnw)
         return
      endif
      if (nein(ip).le.0) return
      ka=0
      kb=0
      tt=0
      do jj=1,nein(ip)
         if (abs(ee-ein(ip,jj)).le.1.e-9_kr*ee) then
            ka=jj
            exit
         endif
      enddo
      if (ka.eq.0) then
         if (ee.le.ein(ip,1)) then
            ka=1
         else if (ee.ge.ein(ip,nein(ip))) then
            ka=nein(ip)
         else
            do jj=2,nein(ip)
               if (ee.lt.ein(ip,jj)) then
                  ka=jj-1
                  kb=jj
                  lw=lwe(ip,jj-1)
                  tt=(ee-ein(ip,jj-1))/(ein(ip,jj)-ein(ip,jj-1))
                  if ((lw.eq.3.or.lw.eq.5).and.ein(ip,jj-1).gt.zero)&
                    tt=log(ee/ein(ip,jj-1))/log(ein(ip,jj)/ein(ip,jj-1))
                  if (lw.eq.1) tt=0
                  exit
               endif
            enddo
         endif
      endif
      if (kb.gt.0.and.tt.le.zero) kb=0
      if (kb.eq.0) then
         m=nodn(ip,ka)
         if (m.gt.0) then
            cnz(1:m)=ndz(nodo(ip,ka)+1:nodo(ip,ka)+m)
            cnt(1:m)=ndt(nodo(ip,ka)+1:nodo(ip,ka)+m)
            cnw(1:m)=ndw(nodo(ip,ka)+1:nodo(ip,ka)+m)
         endif
      else
         nfn=0
         do jj=nodo(ip,ka)+1,nodo(ip,ka)+nodn(ip,ka)
            call fnadd(ndz(jj),ndt(jj),(1-tt)*ndw(jj))
         enddo
         do jj=nodo(ip,kb)+1,nodo(ip,kb)+nodn(ip,kb)
            call fnadd(ndz(jj),ndt(jj),tt*ndw(jj))
         enddo
         call cvcmp(nfn,fnz,fnt,fnw,m,cnz,cnt,cnw)
      endif
      end subroutine getnod
      subroutine exrec(ee,pp0,aa1,zz1)
      ! exact mean damage of the residual after the
      ! independent emission of all the particles (integer
      ! multiplicities from the yields), dN, and of the one-particle
      ! recoil of the driving particle, d1, with the same nodes;
      ! rrt(nrt)=dN/d1.  With one particle in total the one-particle
      ! recoil is already exact (rrt=1 from the moments); with
      ! non-integer yields, more than nvmax particles or a particle
      ! without nodes the mean-energy factor above is kept (nfbk).
      ! (DLA, IAEA, Oct 2026)
      real(kr)::ee,pp0,aa1,zz1
      integer::ip,jj,jm
      real(kr)::yv
      nv=0
      lex=.true.
      do ip=1,np
         yv=yint(ip,ee)
         nmult(ip)=max(nint(yv),0)
         if (abs(yv-nmult(ip)).gt.1.e-4_kr*max(1.e0_kr,yv)) lex=.false.
         nv=nv+nmult(ip)
      enddo
      if (nv.le.1) return
      if (.not.lex.or.nv.gt.nvmax.or.nmult(ipd).lt.1) then
         nfbk=nfbk+1
         return
      endif
      nwk=0
      jm=0
      arx=awr+1
      zrx=zt
      io1=0
      n1=0
      do ip=1,np
         if (nmult(ip).eq.0) cycle
         call getnod(ip,ee,mn)
         if (mn.le.0) then
            nfbk=nfbk+1
            return
         endif
         wkz(nwk+1:nwk+mn)=cnz(1:mn)
         wkt(nwk+1:nwk+mn)=cnt(1:mn)
         wkw(nwk+1:nwk+mn)=cnw(1:mn)
         if (ip.eq.ipd) then
            io1=nwk
            n1=mn
         endif
         do jj=1,nmult(ip)
            jm=jm+1
            nsv(jm)=mn
            iov(jm)=nwk
         enddo
         nwk=nwk+mn
         arx=arx-nmult(ip)*ap(ip)
         zrx=zrx-nmult(ip)*zp(ip)
      enddo
      ! no residual nucleus (all the products are light particles):
      ! no correction, as with the moments
      if (arx.le.0.5_kr.or.zrx.le.0.5_kr) return
      if (n1.eq.0) then
         nfbk=nfbk+1
         return
      endif
      call cvdam(nv,nsv,iov,wkz,wkt,wkw,pp0,zrx,arx,zt,awr,dex,erm)
      nsv(1)=n1
      iov(1)=io1
      call cvdam(1,nsv,iov,wkz,wkt,wkw,pp0,zz1,aa1,zt,awr,d1x,erm)
      rrt(nrt)=1
      if (d1x.gt.zero) rrt(nrt)=dex/d1x
      nexa=nexa+1
      end subroutine exrec
      real(kr) function angpar(jj)
      ! angular parameter of point jj: Legendre f1 (not normalized),
      ! Kalbach r, or the mean cosine of a tabulated distribution (DLA, IAEA)
      integer::jj,ia,lt,nmp,lb
      real(kr)::u1,u2,v1,v2,sn,s1m
      lb=6+ncyc*(jj-1)
      angpar=0
      if (na.lt.1) return
      if (lang.eq.1.or.lang.eq.2) then
         angpar=b(lb+3)
      else if (lang.ge.11.and.lang.le.15) then
         lt=lang-10
         nmp=na/2
         sn=0
         s1m=0
         do ia=1,nmp-1
            u1=b(lb+2+2*ia-1)
            v1=b(lb+2+2*ia)
            u2=b(lb+2+2*ia+1)
            v2=b(lb+2+2*ia+2)
            if (u2.le.u1) cycle
            if (lt.eq.1) then
               sn=sn+v1*(u2-u1)
               s1m=s1m+v1*(u2*u2-u1*u1)/2
            else
               ! linear (log laws approximated as linear)
               sn=sn+(v1+v2)*(u2-u1)/2
               s1m=s1m+(u2-u1)*(v1*(2*u1+u2)+v2*(u1+2*u2))/6
            endif
         enddo
         if (sn.gt.zero) angpar=s1m/sn
      endif
      end function angpar
      real(kr) function akg(jj)
      ! Kalbach slope a given in the file at point jj (LANG=2, NA=2,
      ! ENDF-102 6.2.3.2); -1 when it is computed (DLA, IAEA, 22 Dec 2026)
      integer::jj
      akg=-1
      if (lang.eq.2.and.na.ge.2) akg=b(6+ncyc*(jj-1)+4)
      end function akg

      real(kr) function gmu(ff,par,xe,ag)
      ! f*<mu> from the distribution value ff and the angular parameter
      ! (DLA, IAEA)
      real(kr)::ff,par,xe,ag,a,t
      gmu=0
      if (na.lt.1) return
      if (lang.eq.1) then
         gmu=par
      else if (lang.eq.2) then
         ! slope a given in the file (NA=2) when ag>=0 (DLA, IAEA, 22 Dec 2026)
         if (ag.ge.0) then
            a=ag
         else
            a=bacha(1,izap,izat,en,xe)
         endif
         if (a.gt.1.e-6_kr) then
            gmu=ff*par*(1/tanh(a)-1/a)
         else
            gmu=ff*par*a/3
         endif
      else if (lang.ge.11.and.lang.le.15) then
         gmu=ff*par
      endif
      t=0
      if (ff.gt.zero) t=gmu/ff
      if (t.gt.1) gmu=ff
      if (t.lt.-1) gmu=-ff
      end function gmu
      real(kr) function yint(ip,ee)
      integer::ip,jj,lr,law
      real(kr)::ee
      yint=yy(ip,1)
      if (ny(ip).le.1.or.ee.le.yx(ip,1)) return
      yint=yy(ip,ny(ip))
      if (ee.ge.yx(ip,ny(ip))) return
      do jj=2,ny(ip)
         if (ee.le.yx(ip,jj)) then
            law=2
            do lr=nry(ip),1,-1
               if (jj.le.nby(ip,lr)) law=iny(ip,lr)
            enddo
            if (yx(ip,jj).gt.yx(ip,jj-1)) then
               call terp1(yx(ip,jj-1),yy(ip,jj-1),yx(ip,jj),yy(ip,jj),ee,yint,law)
            else
               yint=yy(ip,jj)
            endif
            return
         endif
      enddo
      end function yint
      subroutine mint(ip,ee,av,cv)
      integer::ip,jj,lw
      real(kr)::ee,av,cv,emx,vc
      if (l6(ip)) then
         ! LAW=6, laboratory moments of the phase space (DLA, IAEA, Oct 2026)
         vc=sqrt(2*ee)/(awr+1)
         emx=0
         if (aps6(ip).gt.ap(ip).and.nps6(ip).gt.1)&
           emx=(aps6(ip)-ap(ip))/aps6(ip)*(awr*ee/(awr+1)+q)
         if (emx.lt.zero) emx=0
         av=ap(ip)*vc
         cv=2*ap(ip)*(emx/(nps6(ip)-1)+ap(ip)*ee/(awr+1)**2)
         return
      endif
      av=pmu(ip,1)
      cv=p2(ip,1)
      ! strict tests: at a repeated incident energy (two tables at the
      ! same energy, a step) the moments are those of the second table,
      ! the upper side, as the yields (yint) and sixbar; the first one
      ! was taken (DLA, IAEA, 24 Dec 2026)
      if (nein(ip).le.1.or.ee.lt.ein(ip,1)) return
      av=pmu(ip,nein(ip))
      cv=p2(ip,nein(ip))
      if (ee.ge.ein(ip,nein(ip))) return
      do jj=2,nein(ip)
         if (ee.lt.ein(ip,jj)) then
            lw=lwe(ip,jj-1)
            if ((lw.eq.4.or.lw.eq.5).and.pmu(ip,jj-1)*pmu(ip,jj).le.zero) lw=lw-2
            if (lw.lt.1.or.lw.gt.5) lw=2
            call terp1(ein(ip,jj-1),pmu(ip,jj-1),ein(ip,jj),pmu(ip,jj),ee,av,lw)
            lw=lwe(ip,jj-1)
            if (lw.lt.1.or.lw.gt.5) lw=2
            call terp1(ein(ip,jj-1),p2(ip,jj-1),ein(ip,jj),p2(ip,jj),ee,cv,lw)
            return
         endif
      enddo
      end subroutine mint
      subroutine e7mom(am7,g0,g1,gp)
      ! integrals over e' of one LAW=7 TAB1 f(e') stored in
      ! b: g0=int f, g1=int f e', gp=int f sqrt(2 am7 e'); histogram
      ! panels exactly, other laws with 8-point Gauss on the linear form
      ! (DLA, IAEA, Oct 2026)
      real(kr)::am7,g0,g1,gp
      integer::nr7,np7,ib7,jp,ir7,int7,iq7
      real(kr)::xa,xb,ya,yb,xm,ym,dx
      g0=0
      g1=0
      gp=0
      nr7=nint(b(5))
      np7=nint(b(6))
      ib7=6+2*nr7
      ir7=1
      do jp=2,np7
         xa=b(ib7+2*jp-3)
         ya=b(ib7+2*jp-2)
         xb=b(ib7+2*jp-1)
         yb=b(ib7+2*jp)
         do while (jp.gt.nint(b(5+2*ir7)).and.ir7.lt.nr7)
            ir7=ir7+1
         enddo
         int7=nint(b(6+2*ir7))
         dx=xb-xa
         if (dx.le.zero) cycle
         if (xa.lt.zero) xa=0
         if (int7.eq.1) then
            g0=g0+ya*dx
            g1=g1+ya*(xb*xb-xa*xa)/2
            gp=gp+ya*sqrt(2*am7)*2*(xb**1.5_kr-xa**1.5_kr)/3
         else
            do iq7=1,ng8
               xm=(xa+xb)/2+dx/2*g8x(iq7)
               ym=ya+(yb-ya)*(xm-xa)/dx
               g0=g0+g8w(iq7)*dx/2*ym
               g1=g1+g8w(iq7)*dx/2*ym*xm
               gp=gp+g8w(iq7)*dx/2*ym*sqrt(2*am7*max(xm,zero))
            enddo
         endif
      enddo
      end subroutine e7mom
   end subroutine oprtab

   real(kr) function oprhef(e)
   !-------------------------------------------------------------------
   ! Interpolate the mean-energy factor of oprtab: mean recoil energy
   ! of the residual after the independent emission of all the
   ! particles of a File 6 reaction over that of the one-particle
   ! recoil.  Used for the upper kinematic limit.
   ! (DLA, IAEA, 18 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::e
   integer::j
   oprhef=1
   if (nrt.le.0) return
   if (e.le.ert(1)) then
      oprhef=het(1)
   else if (e.ge.ert(nrt)) then
      oprhef=het(nrt)
   else
      do j=2,nrt
         if (e.le.ert(j)) then
            oprhef=het(j-1)+(het(j)-het(j-1))*(e-ert(j-1))/(ert(j)-ert(j-1))
            return
         endif
      enddo
   endif
   return
   end function oprhef

   real(kr) function oprfac(e)
   !-------------------------------------------------------------------
   ! Interpolate the OPR damage correction factor of oprtab.
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   real(kr)::e
   integer::j
   oprfac=1
   if (nrt.le.0) return
   if (e.le.ert(1)) then
      oprfac=rrt(1)
   else if (e.ge.ert(nrt)) then
      oprfac=rrt(nrt)
   else
      do j=2,nrt
         if (e.le.ert(j)) then
            oprfac=rrt(j-1)+(rrt(j)-rrt(j-1))*(e-ert(j-1))/(ert(j)-ert(j-1))
            return
         endif
      enddo
   endif
   return
   end function oprfac

   subroutine mt5tab(nin,matd,mtd,za,awr,lct,nk,thr)
   !-------------------------------------------------------------------
   ! Recoil of the residual nuclei of mt5 given in File 6
   ! without distribution (LAW=0), or not given at all (only light
   ! particles and photons).  This corrects incomplete evaluations;
   ! residuals given with their distributions are used as given.
   ! (DLA, IAEA, Oct 2026)
   !
   ! Momentum balance for the light particles i (zap=1..2004, LAW=1
   ! or LAW=7; masses m_i=AWP, yields y_i), laboratory moments:
   !   p0 = sqrt(2 e)                       (neutron mass units, eV)
   !   S2 = sum y_i <p_i**2>,  Sz = sum y_i <p_i mu_i>,  ym = sum y_i m_i
   !   Smz = sum y_i m_i <p_i mu_i>,  Sm2 = sum y_i m_i**2
   ! Drift along the beam  pd = p0 - Sz.  Second moment: the
   ! momenta of the light particles in the cm, q_i = p_i - m_i V with
   ! V = p0/(awr+1), are taken without cross terms (cm-exclusive
   ! emission; the directed part of the lab momenta keeps its
   ! correlation):
   !   D = Sz - ym V,   Q2 = S2 - 2 V Smz + V**2 Sm2 = sum y_i <q_i**2>
   !   <pr**2> = ((awr+1-ym) V)**2 - 2 (awr+1-ym) V D + Q2,
   !   bounded below by pd**2.
   ! Validation against residual recoil spectra evaluated in JENDL-5
   ! (A=19-209, 25-200 MeV): IAEA report on the NJOY2016 HEATR
   ! corrections (2026).
   !   sg**2 = (<pr**2> - pd**2)/3 (isotropic dispersion)
   ! The residual momentum is a displaced 3-d gaussian, pr = pd z + d,
   ! d ~ N(0, sg**2 I); the density of |pr| is
   !   f(p) = p/(pd sg sqrt(2 pi)) [exp(-(p-pd)**2/2sg**2)
   !                              - exp(-(p+pd)**2/2sg**2)]
   ! (maxwellian when pd -> 0), and er = p**2/(2 M).  For each
   ! residual r without distribution (yield y_r, Z_r, M_r=AWP):
   !   damage per mt5 event  d5 = sum y_r <df(p**2/2M_r; Z_r, M_r)>
   !   heating per mt5 event h5 = sum y_r <pr**2>/(2 M_r)
   ! (64-point Gauss rule in p on pd-8sg..pd+8sg).
   ! Reactions without residual (DLA, IAEA, 18 Dec 2026; one rule, it
   ! replaces the effective residual with fractional z and a used only
   ! where the section gave no residual and the yields were balanced
   ! within 5 %, 10 Nov 2026): at each energy fm = 1 - sum of the
   ! residual yields is the fraction of the mt5 reactions without
   ! residual (1 when no residual is given).  Where fm > 0.05 one extra
   ! residual with yield min(fm, 2 (fm - 0.05)) (gradual entry, 21 Dec
   ! 2026; it was fm) is added, with the charge and the nucleons
   ! missing per such reaction (z and a of all products from zap),
   ! rounded down to integers:
   !   Z_x = int((Z - sum y z)/fm),  A_x = int((A + 1 - sum y a)/fm),
   !   M_x = A_x/amassn,  heating y_x <pr**2>/(2 M_x),  damage y_x <df>.
   ! It is added only when it is a nucleus (Z_x > 2, A_x > 4, A_x not
   ! above the compound, Z_x/A_x in 0.25-0.67), all light particles
   ! have moments and no residual yield is negative at that energy,
   ! and never in a section whose products exceed the charge or the
   ! nucleons of the compound by more than 0.1 % at any energy (the
   ! energies of the light-particle distributions and of all yields
   ! above the threshold, both sides of the discontinuities): the
   ! yields are then inconsistent (message).  The residuals given are
   ! used with their yields.  One bound light particle not given
   ! (p, d, t, he3, he4, integer within 0.05; 10 Nov 2026c) is still
   ! taken as the residual where the section gives no residual at
   ! all (sum below 0.01); otherwise the deficit is an inconsistency
   ! of the light-particle yields (light targets, or the first table
   ! at the threshold of a high-energy extension, e.g. TENDL-2010 Li-6
   ! and Li-7 in FENDL-3.2) and no recoil is added.
   ! Moments of the light particles: LAW=1 (all LANG, as in
   ! oprtab, frame from LCT) and LAW=7 (laboratory; 8-point Gauss rule
   ! in each E' panel, linear in mu).  The table (e5t,d5t,h5t) is built
   ! on the incident energies of the light particles; n5t=0 when no
   ! correction is needed or possible.  The charge balance
   ! sum y Z(all products) = Z is checked and a message is given for a
   ! deviation larger than 5% (inconsistent yields) at energies above
   ! the mt5 threshold thr.
   ! The tape is repositioned after the HEAD record of the section.
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   use endf
   use util   ! provides error,mess
   use mainio ! provides nsyso
   use physics, only: amassn
   ! externals
   integer::nin,matd,mtd,lct,nk
   real(kr)::za,awr,thr
   ! internals
   ! npm 12 -> 50: several subsections (LIP) of the same light particle
   ! (preprocessed MT201-207 evaluations; 17 needed in NDLIB), nym 2000
   ! -> 10000 (2620 needed), nem 1000 -> 2000, nrsm 1500 -> 2000
   ! (DLA, IAEA, 4-5 Nov 2026)
   ! nem 2000 -> 6000: the moments are also stored at sub-nodes between
   ! the incident energies of the tables (DLA, IAEA, 23 Dec 2026)
   integer,parameter::npm=50,nem=6000,nym=10000,nrm=20,nrsm=2000
   integer,parameter::npool=600000,nbmax=400000
   integer::np,ik,nb,nw,l,law,lang,lep,ne,ie,i,j,k,iq
   integer::izap,izat,nr,ny(npm),nein(npm),nmu,imu,lw,nr2,lfr
   integer::nbt2(nrm),int2(nrm),nry(npm),nby(npm,nrm),iny(npm,nrm)
   integer::lwe(npm,nem),nres,nres0,nu,iu,ipool,inc,ir,jr,nrr
   integer::lawr(nrsm),ioff(nrsm),nyr(nrsm),nrrr(nrsm)
   integer::nbr(nrsm,4),inr(nrsm,4)
   real(kr)::zp(npm),ap(npm),yx(npm,nym),yy(npm,nym)
   real(kr)::ein(npm,nem),pmu(npm,nem),p2(npm,nem)
   real(kr)::zr5(nrsm),ar5(nrsm)
   real(kr)::en,am,vcm,emean
   real(kr)::e,p0,y,sz,s2,ym,yz,pr2,pd,sg2,dsum,hsum,yres,qz,zt,dev
   real(kr)::devmax,edev,zeff,aeff,yr,pm,cv
   real(kr)::smz,sm2,vc5,dz5,sq2
   real(kr)::hd(6),ylight,yall
   real(kr),allocatable::b(:),pool(:),eu(:),yt(:)
   integer::nadd0,neff
   ! effective residual checks and energy cap (DLA, IAEA, 10 Nov 2026)
   integer::nlite,nnegy,npdn
   real(kr)::szmx,epd1,epd2
   real(kr)::ycheck,qa,devamax,dva
   real(kr),parameter::tolb5=0.05e0_kr
   ! LAW=0 products as residuals and light-particle deficit
   ! (DLA, IAEA, 10 Nov 2026c)
   logical::light5
   integer::izr5,iar5,nlit5
   ! sum of the residual yields where LAW=0 residuals are used: a
   ! value far from 1 (one residual per event) scales the recoil;
   ! message only, the evaluated yields are kept (DLA, IAEA, 15 Nov 2026)
   integer::nysum
   real(kr)::ysmin,ysmax
   real(kr)::fz5
   ! one rule for the reactions without residual: extra residual with
   ! z and a rounded down, never with excess of charge or nucleons
   ! (DLA, IAEA, 18 Dec 2026)
   integer,parameter::ncmax5=50000
   integer::nap(npm),nar5(nrsm),nc5,ic5,iacmp,nexc5,ninc5
   real(kr)::fm5,zsn5,asn5,ymn5,yzn,yan,exc5,eexc5,qzn,qan,am5e
   real(kr)::fp5min,fp5max,yx5
   real(kr),allocatable::ec5(:)
   ! energies of the evaluation, without the nodes of the grid
   ! (DLA, IAEA, 23 Dec 2026)
   integer::nu0
   real(kr),allocatable::eu0(:)
   logical::lexc5,lfull5
   real(kr),parameter::tolx5=1.e-3_kr
   real(kr),parameter::tolf5=0.05e0_kr
   real(kr),parameter::ymin5=0.01e0_kr
   character(60)::strng,strng2
   ! grid nodes in the recoil table (DLA, IAEA, 22 Dec 2026)
   integer,parameter::nmax5=20000
   integer::ng5,nk5
   real(kr)::dl5,xl5,e05,elo5
   ! moments by unit base between the incident energies of the tables,
   ! at sub-nodes (DLA, IAEA, 23 Dec 2026)
   integer,parameter::levm5=6
   real(kr),parameter::tolm5=5.e-4_kr
   integer::lwlo
   logical::oklo,okhi,lnemw2
   real(kr)::elot,ehit,q1lo,qmlo,q1hi,qmhi
   real(kr),dimension(:),allocatable::tlo,thi,u1,u2
   ! truncation warnings (DLA, IAEA, 5 Nov 2026)
   character(60)::strt
   logical::lnemw
   real(kr)::eu1,eu2
   real(kr),parameter::zero=0
   real(kr),parameter::tiny=1.e-8_kr

   n5t=0
   allocate(b(nbmax))
   allocate(pool(npool))
   izat=nint(za)
   zt=int(za/1000)
   lnemw=.false.
   lnemw2=.false.
   np=0
   nres=0
   nres0=0
   ipool=0
   inc=0
   do ik=1,nk
      l=1
      call tab1io(nin,0,0,b(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         if (l.gt.nbmax-10000) call error('mt5tab','storage',' ')
         call moreio(nin,0,0,b(l),nb,nw)
         l=l+nw
      enddo
      izap=nint(b(1))
      law=nint(b(4))
      nr=nint(b(5))
      i=0
      ! light particles with moments: n, p, d, t, he3, he4 not given
      ! with LAW=0; a product given with LAW=0 (unknown distribution)
      ! is a residual whatever its zap, e.g. H-4 to H-7 in JENDL-5
      ! Be-7 and Be-10 (DLA, IAEA, 10 Nov 2026c)
      light5=izap.eq.1.or.((izap.eq.1001.or.izap.eq.1002.or.&
        izap.eq.1003.or.izap.eq.2003.or.izap.eq.2004).and.law.ne.0)
      if (light5) then
         if (np.ge.npm) call error('mt5tab','too many light particles','increase npm')
         np=np+1
         i=np
         zp(np)=int(izap/1000)
         nap(np)=mod(izap,1000)
         ap(np)=b(2)
         if (nint(b(6)).gt.nym) then
            write(strt,'(''mt'',i3,'' zap'',i5,'': yield of'',i6,&
              &'' points >'',i6)') mtd,izap,nint(b(6)),nym
            call mess('mt5tab',strt,'yield truncated (nym)')
         endif
         if (nr.gt.nrm) then
            write(strt,'(''mt'',i3,'' zap'',i5,'': yield nr'',i5,&
              &'' >'',i4)') mtd,izap,nr,nrm
            call mess('mt5tab',strt,'interpolation regions truncated (nrm)')
         endif
         ny(np)=min(nint(b(6)),nym)
         nry(np)=min(nr,nrm)
         do j=1,nry(np)
            nby(np,j)=nint(b(5+2*j))
            iny(np,j)=nint(b(6+2*j))
         enddo
         do j=1,ny(np)
            yx(np,j)=b(6+2*nr+2*j-1)
            yy(np,j)=b(6+2*nr+2*j)
         enddo
         nein(np)=0
         if (law.ne.1.and.law.ne.7) then
            inc=1
            ! message for any light particle not LAW=1 or 7
            ! (DLA, IAEA, Oct 2026)
            write(strng,'(''mt5 light particle'',i6,'' given with LAW='',&
              &i3)') izap,law
            call mess('mt5tab',strng,&
              'moments not computed (LAW=1 or 7 only)')
         endif
      else if (izap.gt.1000) then
         if (nres.ge.nrsm) call error('mt5tab','too many residuals','increase nrsm')
         nres=nres+1
         lawr(nres)=law
         if (law.eq.0) nres0=nres0+1
         ! unexpected representation of a residual (DLA, IAEA, Oct 2026)
         if (law.eq.6.or.law.lt.0) then
            write(strng,'(''mt5 residual'',i7,'' given with LAW='',i3)')&
              izap,law
            call mess('mt5tab',strng,'unexpected law for a residual')
         endif
         zr5(nres)=int(izap/1000)
         nar5(nres)=mod(izap,1000)
         ar5(nres)=b(2)
         nyr(nres)=nint(b(6))
         nrrr(nres)=min(nr,4)
         do j=1,nrrr(nres)
            nbr(nres,j)=nint(b(5+2*j))
            inr(nres,j)=nint(b(6+2*j))
         enddo
         if (ipool+2*nyr(nres).gt.npool) call error('mt5tab',&
           'yield storage exceeded',' ')
         ioff(nres)=ipool
         do j=1,2*nyr(nres)
            pool(ipool+j)=b(6+2*nr+j)
         enddo
         ipool=ipool+2*nyr(nres)
      endif
      if (law.eq.1.or.law.eq.2.or.law.eq.5) then
         call tab2io(nin,0,0,b(1),nb,nw)
         lang=nint(b(3))
         lep=nint(b(4))
         ne=nint(b(6))
         if (nint(b(5)).gt.nrm) then
            write(strt,'(''mt'',i3,'' law'',i2,'': tab2 nr'',i5,'' >'',&
              &i4)') mtd,law,nint(b(5)),nrm
            call mess('mt5tab',strt,'interpolation regions truncated (nrm)')
         endif
         nr2=min(nint(b(5)),nrm)
         do j=1,nr2
            nbt2(j)=nint(b(5+2*j))
            int2(j)=nint(b(6+2*j))
         enddo
         oklo=.false.
         do ie=1,ne
            l=1
            call listio(nin,0,0,b(l),nb,nw)
            l=l+nw
            do while (nb.ne.0)
               if (l.gt.nbmax-10000) call error('mt5tab','storage',' ')
               call moreio(nin,0,0,b(l),nb,nw)
               l=l+nw
            enddo
            if (i.gt.0.and.nein(max(i,1)).ge.nem.and..not.lnemw) then
               write(strt,'(''mt'',i3,'': more than'',i6,&
                 &'' incident energies'')') mtd,nem
               call mess('mt5tab',strt,'energies above ignored (nem)')
               lnemw=.true.
            endif
            if (i.gt.0.and.law.eq.1.and.nein(max(i,1)).lt.nem) then
               en=b(2)
               am=ap(i)
               call mom1(b,en,q1hi,qmhi,okhi)
               if (okhi) then
                  lw=int2(nr2)
                  do j=nr2,1,-1
                     if (ie+1.le.nbt2(j)) lw=int2(j)
                  enddo
                  if (lw.gt.20) lw=lw-20
                  ! frame of the data: laboratory for LCT=1 and for
                  ! particles heavier than alpha with LCT=3, else CM
                  lfr=2
                  if (lct.eq.1) lfr=1
                  ! moments between this table and the one below by
                  ! unit base, at sub-nodes (DLA, IAEA, 23 Dec 2026)
                  ehit=en
                  call keep5(l-1)
                  if (oklo) then
                     if (lwlo.ne.1.and.ehit.gt.elot) call ubsub(i,lfr)
                  endif
                  call store(i,en,lw,q1hi,qmhi,lfr)
                  call move_alloc(thi,tlo)
                  elot=en
                  q1lo=q1hi
                  qmlo=qmhi
                  lwlo=lw
               endif
               oklo=okhi
            endif
         enddo
      else if (law.eq.6) then
         call contio(nin,0,0,b(1),nb,nw)
      else if (law.eq.7) then
         call tab2io(nin,0,0,b(1),nb,nw)
         ne=nint(b(6))
         if (nint(b(5)).gt.nrm) then
            write(strt,'(''mt'',i3,'' law'',i2,'': tab2 nr'',i5,'' >'',&
              &i4)') mtd,law,nint(b(5)),nrm
            call mess('mt5tab',strt,'interpolation regions truncated (nrm)')
         endif
         nr2=min(nint(b(5)),nrm)
         do j=1,nr2
            nbt2(j)=nint(b(5+2*j))
            int2(j)=nint(b(6+2*j))
         enddo
         oklo=.false.
         do ie=1,ne
            ! the whole table in b, TAB2 and the TAB1 of each cosine
            ! (each TAB1 was read over the one before), for the unit
            ! base between tables (DLA, IAEA, 23 Dec 2026)
            l=1
            call tab2io(nin,0,0,b(l),nb,nw)
            en=b(2)
            nmu=nint(b(6))
            l=l+nw
            do imu=1,nmu
               if (i.eq.0) l=1
               if (l.gt.nbmax-10000) call error('mt5tab','storage',' ')
               call tab1io(nin,0,0,b(l),nb,nw)
               l=l+nw
               do while (nb.ne.0)
                  if (l.gt.nbmax-10000) call error('mt5tab','storage',' ')
                  call moreio(nin,0,0,b(l),nb,nw)
                  l=l+nw
               enddo
            enddo
            if (i.gt.0.and.nein(max(i,1)).ge.nem.and..not.lnemw) then
               write(strt,'(''mt'',i3,'': more than'',i6,&
                 &'' incident energies'')') mtd,nem
               call mess('mt5tab',strt,'energies above ignored (nem)')
               lnemw=.true.
            endif
            if (i.gt.0.and.nein(max(i,1)).lt.nem) then
               am=ap(i)
               call mom7(b,q1hi,qmhi,okhi)
               if (okhi) then
                  lw=int2(nr2)
                  do j=nr2,1,-1
                     if (ie+1.le.nbt2(j)) lw=int2(j)
                  enddo
                  if (lw.gt.20) lw=lw-20
                  ehit=en
                  call keep5(l-1)
                  if (oklo) then
                     if (lwlo.ne.1.and.ehit.gt.elot) call ubsub(i,1)
                  endif
                  call store(i,en,lw,q1hi,qmhi,1)
                  call move_alloc(thi,tlo)
                  elot=en
                  q1lo=q1hi
                  qmlo=qmhi
                  lwlo=lw
               endif
               oklo=okhi
            endif
         enddo
      else if (law.lt.0) then
         inc=1
      endif
   enddo

   if (lnemw2) then
      write(strt,'(''mt'',i3,'': more than'',i6,'' energies'')') mtd,nem
      call mess('mt5tab',strt,'moments lin-lin where sub-nodes are missing (nem)')
   endif
   ! union of the incident energies of the light particles
   nu=0
   allocate(eu(npm*nem+3*npm*nym+20000+ngr))
   do i=1,np
      do k=1,nein(i)
         nu=nu+1
         eu(nu)=ein(i,k)
      enddo
   enddo
   call sortu(eu,nu)
   ! the yields have their own energies between those of the
   ! distributions (the table was lin-lin across them: damage up to
   ! 9 % off at 174 MeV in Sm-144, yields given at 180 MeV between
   ! the distributions of 160 and 200 MeV): the energies of the
   ! yields of the light particles are added, both sides of the
   ! discontinuities, inside the range of the distributions; they do
   ! not grow with the number of residuals, whose yields are on the
   ! same incident grid of the evaluation (DLA, IAEA, 20 Dec 2026)
   if (nu.gt.1) then
      eu1=eu(1)
      eu2=eu(nu)
      do i=1,np
         do j=1,ny(i)
            call addeu(yx(i,j))
            if (j.gt.1) then
               if (yx(i,j).le.yx(i,j-1)) then
                  call addeu(yx(i,j)*(1-1.e-6_kr))
                  call addeu(yx(i,j)*(1+1.e-6_kr))
               endif
            endif
         enddo
      enddo
      call sortu(eu,nu)
   endif
   ! every node of the grid of the pendf tape above the mt5 threshold,
   ! inside the range of the distributions: the recoil is computed at
   ! the nodes, with the yields of all the products (residuals
   ! included) evaluated there with their laws; it was interpolated
   ! lin-lin between the energies of the distributions and of the
   ! light-particle yields, and depended on how densely the same
   ! yields were tabulated (FENDL-3.2d O-18: MT444 2.5 %, MT301 0.6 %)
   ! (DLA, IAEA, 22 Dec 2026)
   ! the nodes start at the last zero of the light-particle yields
   ! (below it the table is zero: nothing is emitted; FENDL-3.2d
   ! Fe-56 gives the MT5 yields from 1e-5 eV, zero up to 6 MeV);
   ! at most nmax5 nodes: above it, nodes spaced in log e by
   ! ln(eu2/elo5)/nmax5 (the energies of the distributions and of the
   ! yields are always in the table), with a message
   ! the checks of the balance of the section (message, excess of
   ! charge or nucleons that decides whether a residual may be added)
   ! are made at the energies of the evaluation: those of the
   ! distributions and of the yields.  Since the table has a row at
   ! every node of the grid they were also made at the nodes, and the
   ! decision for the whole section changed with the grid (FENDL-3.2d
   ! Fe-57: no residual added when the tape had more nodes).
   ! (DLA, IAEA, 23 Dec 2026)
   nu0=nu
   allocate(eu0(max(nu0,1)))
   eu0(1:nu0)=eu(1:nu0)
   if (nu.gt.1.and.ngr.gt.0) then
      e05=eu2
      do i=1,np
         if (nein(i).eq.0) cycle
         do j=1,ny(i)
            if (yy(i,j).gt.zero) then
               e05=min(e05,yx(i,max(j-1,1)))
               exit
            endif
         enddo
      enddo
      elo5=max(thr*(1-1.e-9_kr),e05,eu1)
      ng5=0
      do j=1,ngr
         if (egr(j).ge.elo5.and.egr(j).gt.eu1.and.egr(j).lt.eu2)&
           ng5=ng5+1
      enddo
      dl5=0
      if (ng5.gt.nmax5) dl5=log(eu2/elo5)/nmax5
      xl5=0
      nk5=0
      do j=1,ngr
         if (egr(j).lt.elo5.or.egr(j).le.eu1.or.egr(j).ge.eu2) cycle
         if (dl5.gt.zero.and.xl5.gt.zero) then
            if (log(egr(j)/xl5).lt.dl5) cycle
         endif
         xl5=egr(j)
         nk5=nk5+1
         call addeu(egr(j))
      enddo
      if (dl5.gt.zero) then
         write(strng,'(''mt5 recoil table:'',i7,'' grid nodes, limit'',&
           &i6)') ng5,nmax5
         write(strng2,'(i6,'' nodes used, spaced in log e'')') nk5
         call mess('mt5tab',strng,strng2)
      endif
      call sortu(eu,nu)
   endif

   ! charge balance of all products, at energies above the threshold
   ! where residual yields are given (sum of residual yields >= 0.01)
   ! nucleon balance as well (DLA, IAEA, 10 Nov 2026)
   devmax=0
   devamax=0
   edev=0
   do iu=1,nu0
      e=eu0(iu)
      if (e.lt.thr) cycle
      qz=0
      qa=0
      ylight=0
      do i=1,np
         y=yint(i,e)
         qz=qz+y*zp(i)
         qa=qa+y*ap(i)
         ylight=ylight+y
      enddo
      yall=0
      do k=1,nres
         yr=yres5(k,e)
         qz=qz+yr*zr5(k)
         qa=qa+yr*ar5(k)
         yall=yall+yr
      enddo
      if (ylight.gt.zero.and.yall.ge.ymin5) then
         dev=(qz-zt)/zt
         if (abs(dev).gt.abs(devmax)) then
            devmax=dev
            edev=e
         endif
         dva=(qa-(awr+1))/(awr+1)
         if (abs(dva).gt.abs(devamax)) devamax=dva
      endif
   enddo
   if (abs(devmax).gt.0.05_kr) then
      write(strng,'(''mt5 charge balance off by'',1p,e10.2,''%'')')&
        100*devmax
      write(strng2,'(''at e='',1p,e10.3,'' ev: inconsistent yields'')')&
        edev
      call mess('mt5tab',strng,strng2)
   endif

   ! excess of charge or nucleons of all products (z and a of zap),
   ! at the energies of the light-particle distributions and of all
   ! yields above the threshold, both sides of the discontinuities:
   ! with an excess above 0.1 % anywhere, no residual is added in this
   ! section (DLA, IAEA, 18 Dec 2026)
   iacmp=mod(izat,1000)+1
   allocate(ec5(ncmax5))
   lfull5=.false.
   nc5=0
   do iu=1,nu0
      call addg5(eu0(iu))
   enddo
   deallocate(eu0)
   do i=1,np
      do j=1,ny(i)
         call addg5(yx(i,j))
         if (j.gt.1) then
            if (yx(i,j).le.yx(i,j-1)) call addg5(yx(i,j)*(1-1.e-6_kr))
         endif
      enddo
   enddo
   do k=1,nres
      do j=1,nyr(k)
         call addg5(pool(ioff(k)+2*j-1))
         if (j.gt.1) then
            if (pool(ioff(k)+2*j-1).le.pool(ioff(k)+2*j-3))&
              call addg5(pool(ioff(k)+2*j-1)*(1-1.e-6_kr))
         endif
      enddo
   enddo
   if (lfull5) call mess('mt5tab','balance grid truncated (ncmax5)',' ')
   exc5=0
   eexc5=0
   do ic5=1,nc5
      e=ec5(ic5)
      qzn=0
      qan=0
      do i=1,np
         y=yint(i,e)
         qzn=qzn+y*zp(i)
         qan=qan+y*nap(i)
      enddo
      do k=1,nres
         yr=yres5(k,e)
         qzn=qzn+yr*zr5(k)
         qan=qan+yr*nar5(k)
      enddo
      dev=max((qzn-zt)/zt,(qan-iacmp)/iacmp)
      if (dev.gt.exc5) then
         exc5=dev
         eexc5=e
      endif
   enddo
   lexc5=exc5.gt.tolx5
   deallocate(ec5)

   ! recoil of the residuals without distribution (LAW=0), and of one
   ! extra residual for the reactions without residual
   if (np.gt.0.and.inc.ne.0.and.(nres0.gt.0.or.nres.eq.0)) then
      call mess('mt5tab','mt5 light particle without LAW=1 or 7',&
        'no recoil for residuals without distribution')
   else if (np.gt.0) then
      allocate(yt(nu))
      if (allocated(e5t)) deallocate(e5t,d5t,h5t)
      allocate(e5t(nu),d5t(nu),h5t(nu))
      nadd0=0
      neff=0
      nlite=0
      nnegy=0
      npdn=0
      szmx=0
      epd1=0
      epd2=0
      nlit5=0
      nysum=0
      ysmin=1.e30_kr
      ysmax=0
      nexc5=0
      ninc5=0
      fp5min=1.e30_kr
      fp5max=0
      do iu=1,nu
         e=eu(iu)
         p0=sqrt(2*e)
         sz=0
         s2=0
         ym=0
         yz=0
         smz=0
         sm2=0
         yzn=0
         yan=0
         do i=1,np
            y=yint(i,e)
            yzn=yzn+y*zp(i)
            yan=yan+y*nap(i)
            if (y.le.zero.or.nein(i).eq.0) cycle
            call mint(i,e,pm,cv)
            sz=sz+y*pm
            s2=s2+y*cv
            ym=ym+y*ap(i)
            yz=yz+y*zp(i)
            smz=smz+y*ap(i)*pm
            sm2=sm2+y*ap(i)*ap(i)
         enddo
         ! no cross terms between the cm momenta q_i=p_i-m_i V
         ! (DLA, IAEA, Oct 2026)
         vc5=p0/(awr+1)
         dz5=sz-ym*vc5
         sq2=s2-2*vc5*smz+vc5*vc5*sm2
         pr2=((awr+1-ym)*vc5)**2-2*(awr+1-ym)*vc5*dz5+sq2
         pd=p0-sz
         if (pr2.lt.pd*pd) pr2=pd*pd
         sg2=(pr2-pd*pd)/3
         dsum=0
         hsum=0
         yres=0
         yall=0
         zsn5=0
         asn5=0
         ymn5=0
         do k=1,nres
            yr=yres5(k,e)
            yall=yall+yr
            zsn5=zsn5+yr*zr5(k)
            asn5=asn5+yr*nar5(k)
            ymn5=min(ymn5,yr)
         enddo
         if (pr2.gt.zero.and.ym.gt.zero.and.e.ge.thr) then
            ! residuals given without distribution: evaluated yields
            if (yall.ge.ymin5) then
               do k=1,nres
                  if (lawr(k).ne.0) cycle
                  yr=yres5(k,e)
                  if (yr.le.zero) cycle
                  if (idame.gt.0) dsum=dsum+yr*dnc(ar5(k),zr5(k))
                  hsum=hsum+yr*pr2/(2*ar5(k))
                  yres=yres+yr
               enddo
               if (yres.gt.zero) then
                  nadd0=nadd0+1
                  ysmin=min(ysmin,yall)
                  ysmax=max(ysmax,yall)
                  if (abs(yall-1).gt.tolb5) nysum=nysum+1
               endif
            endif
            ! reactions without residual, fm5 per mt5 event (the sum
            ! of the residual yields is below 1, or no residual is
            ! given): one extra residual with yield fm5 and the charge
            ! and nucleons missing per such reaction, rounded down,
            ! when it is a nucleus (z>2, a>4, a not above the compound,
            ! z/a in 0.25-0.67); never when the products of the section
            ! exceed the charge or the nucleons at any energy (lexc5),
            ! a light particle has no moments or a residual yield is
            ! negative.  This replaces the rule for the energies
            ! without residuals (yields balanced within 5 %, mean
            ! residual with fractional z and a).
            ! (DLA, IAEA, 18 Dec 2026)
            ! the extra residual enters gradually above tolf5, with the
            ! yield min(fm5, 2 (fm5 - tolf5)): the full fm5 from 2 tolf5
            ! (it entered with fm5 at once: a step of the recoil where
            ! the sum of the residual yields crosses 1 - tolf5; the
            ! tolerance stays because some evaluations give products
            ! after beta decay) (DLA, IAEA, 21 Dec 2026)
            fm5=1-yall
            yx5=min(fm5,2*(fm5-tolf5))
            if (fm5.gt.tolf5) then
               if (lexc5) then
                  nexc5=nexc5+1
               else if (inc.ne.0) then
                  ninc5=ninc5+1
               else if (ymn5.lt.zero) then
                  nnegy=nnegy+1
               else
                  zeff=(zt-yzn-zsn5)/fm5
                  aeff=(iacmp-yan-asn5)/fm5
                  izr5=int(zeff+tolx5)
                  iar5=int(aeff+tolx5)
                  if (izr5.gt.2.and.iar5.gt.4.and.iar5.le.iacmp.and.&
                    4*izr5.ge.iar5.and.100*izr5.le.67*iar5) then
                     ! the integers (rounded down) decide whether the
                     ! extra residual is a nucleus; its recoil energy
                     ! and its damage are computed with the mean charge
                     ! and mass themselves (not above the compound
                     ! nucleus).  With the integers they stepped where
                     ! the charge or the mass missing per reaction
                     ! crosses an integer, and a mass of 17.999 was
                     ! taken as 17 (FENDL-3.2d O-18: heating of the
                     ! residual +4.9 % at 26 MeV, mt444 -2.6 and -6.5 %
                     ! at 20.4 and 20.7 MeV).  (DLA, IAEA, 23 Dec 2026)
                     aeff=min(aeff,real(iacmp,kr))
                     zeff=min(zeff,zt)
                     am5e=aeff/amassn
                     if (idame.gt.0) dsum=dsum+yx5*dnc(am5e,zeff)
                     hsum=hsum+yx5*pr2/(2*am5e)
                     yres=yres+yx5
                     neff=neff+1
                     fp5min=min(fp5min,fm5)
                     fp5max=max(fp5max,fm5)
                  else if (yall.lt.ymin5) then
                     ! one bound light particle not given in File 6
                     ! (p, d, t, he3, he4; integer within 0.05), as
                     ! before (DLA, IAEA, 10 Nov 2026c)
                     zeff=zt-yz
                     aeff=awr+1-ym
                     izr5=nint(zeff)
                     iar5=nint(aeff)
                     fz5=max(abs(zeff-izr5),abs(aeff-iar5))
                     if (fz5.le.tolf5.and.((izr5.eq.1.and.iar5.ge.1.and.&
                       iar5.le.3).or.(izr5.eq.2.and.(iar5.eq.3.or.&
                       iar5.eq.4)))) then
                        if (idame.gt.0) dsum=dnc(aeff,zeff)
                        hsum=pr2/(2*aeff)
                        yres=1
                        neff=neff+1
                        nlit5=nlit5+1
                     else
                        if (zeff.gt.zero.or.aeff.gt.zero) nlite=nlite+1
                     endif
                  else
                     nlite=nlite+1
                  endif
               endif
            endif
         endif
         ! negative drift where a recoil is added (DLA, IAEA, 18 Dec 2026)
         if (pd.lt.zero.and.(dsum.gt.zero.or.hsum.gt.zero)) then
            npdn=npdn+1
            if (npdn.eq.1) epd1=e
            epd2=e
            if (sz.gt.szmx*p0) szmx=sz/p0
         endif
         n5t=n5t+1
         e5t(n5t)=e
         d5t(n5t)=dsum
         h5t(n5t)=hsum
         yt(n5t)=yres
      enddo
      if (nexc5.gt.0) then
         write(strng,'(''mt5 products exceed charge or nucleons by'',&
           &f8.2,''%'')') 100*exc5
         write(strng2,'(''at e='',1p,e10.3,'' ev: no residual added at'',&
           &i5,'' en.'')') eexc5,nexc5
         call mess('mt5tab',strng,strng2)
      endif
      if (ninc5.gt.0) then
         write(strng,'(''mt5 reactions without residual at'',i5,&
           &'' energies'')') ninc5
         call mess('mt5tab',strng,&
           'light particle without moments: no residual added')
      endif
      if (npdn.gt.0) then
         ! the light particles carry more forward momentum than the
         ! neutron brings: the file does not conserve momentum there;
         ! the recoil is computed with the drift as it results
         ! (DLA, IAEA, 18 Dec 2026)
         write(strng,'(''mt5 light particles carry up to'',f6.2,&
           &'' x the neutron'')') szmx
         write(strng2,'(''momentum forward at'',i4,'' energies,'',&
           &1p,e9.2,''-'',e9.2,'' eV'')') npdn,epd1,epd2
         call mess('mt5tab',strng,strng2)
      endif
      if (nnegy.gt.0) then
         write(strng,'(''mt5 negative residual yield at'',i5,&
           &'' energies'')') nnegy
         call mess('mt5tab',strng,&
           'inconsistent yields: no effective residual there')
      endif
      if (nlite.gt.0) then
         write(strng,'(''mt5 charge/mass deficit at'',i5,&
           &'' energies is not a nucleus'')') nlite
         call mess('mt5tab',strng,&
           'nor a bound light particle: no recoil added')
      endif
      if (nysum.gt.0) then
         write(strng,'(''mt5 residual yields sum to'',f7.3,'' -'',f8.3,&
           &'' per event'')') ysmin,ysmax
         write(strng2,'(''at'',i5,'' energies: recoil and damage with '',&
           &''evaluated yields'')') nysum
         call mess('mt5tab',strng,strng2)
      endif
      if (nlit5.gt.0) then
         write(strng,'(''mt5 deficit is a light particle at'',i5,&
           &'' energies'')') nlit5
         call mess('mt5tab',strng,&
           '(p,d,t,he3,he4 not given): effective residual')
      endif
      if (nadd0.eq.0.and.neff.eq.0) then
         n5t=0
      else
         if (nadd0.gt.0) then
            write(strng,'(''mt5 has'',i4,'' residuals without '',&
              &''distribution'')') nres0
            call mess('mt5tab',strng,&
              'recoil from momentum balance')
         endif
         if (neff.gt.0) then
            write(strng,'(''mt5 reactions without residual at'',i5,&
              &'' energies'')') neff
            write(strng2,'(''extra residual (z,a rounded down), yield'',&
              &f6.3,'' -'',f6.3)') fp5min,fp5max
            if (fp5min.gt.fp5max) write(strng2,'(''extra residual: '',&
              &''light particle not given'')')
            call mess('mt5tab',strng,strng2)
         endif
         if (iprint.eq.1) then
            write(nsyso,'(/&
              &'' mt5: recoil of residuals without distribution''/&
              &''           e       yield     <er>(ev)   damage(ev)'')')
            do iu=1,n5t
               if (yt(iu).gt.zero) then
                  write(nsyso,'(1x,1p,4e12.4)')&
                    e5t(iu),yt(iu),h5t(iu)/yt(iu),d5t(iu)
               else
                  write(nsyso,'(1x,1p,4e12.4)') e5t(iu),zero,zero,zero
               endif
            enddo
         endif
      endif
      deallocate(yt)
   endif
   deallocate(eu)
   deallocate(pool)
   deallocate(b)
   ! reposition the tape after the HEAD record of the section
   call findf(matd,6,mtd,nin)
   call contio(nin,0,0,hd,nb,nw)
   return

   contains

      subroutine addeu(x)
      ! energy of a yield added to the grid of the table, inside the
      ! range of the distributions (DLA, IAEA, 20 Dec 2026)
      real(kr)::x
      if (x.le.eu1.or.x.ge.eu2) return
      if (nu.ge.size(eu)) return
      nu=nu+1
      eu(nu)=x
      end subroutine addeu

      subroutine store(ip,ee,lww,em,pmm,lf)
      ! moments of particle ip at incident energy ee, transformed to
      ! the laboratory when given in the centre of mass (lf=2) (DLA, IAEA)
      integer::ip,lww,lf,kk
      real(kr)::ee,em,pmm,v
      nein(ip)=nein(ip)+1
      kk=nein(ip)
      ein(ip,kk)=ee
      lwe(ip,kk)=lww
      pmu(ip,kk)=pmm
      p2(ip,kk)=2*ap(ip)*em
      if (lf.eq.2) then
         v=sqrt(2*ee)/(awr+1)
         p2(ip,kk)=p2(ip,kk)+2*ap(ip)*v*pmu(ip,kk)+ap(ip)*ap(ip)*v*v
         pmu(ip,kk)=pmu(ip,kk)+ap(ip)*v
      endif
      end subroutine store

      subroutine keep5(n)
      ! copy of the table in b (n words) as the upper table thi
      ! (DLA, IAEA, 23 Dec 2026)
      integer::n
      if (allocated(thi)) then
         if (size(thi).lt.n) deallocate(thi)
      endif
      if (.not.allocated(thi)) allocate(thi(n))
      thi(1:n)=b(1:n)
      end subroutine keep5

      subroutine labm(ip,ee,em,pmm,lf,pl,cl)
      ! laboratory moments <p mu> (pl) and <p**2> (cl) of particle ip at
      ! ee from the mean energy em and <p mu> pmm in the frame of the
      ! data, as store (DLA, IAEA, 23 Dec 2026)
      integer::ip,lf
      real(kr)::ee,em,pmm,pl,cl,v
      pl=pmm
      cl=2*ap(ip)*em
      if (lf.eq.2) then
         v=sqrt(2*ee)/(awr+1)
         cl=cl+2*ap(ip)*v*pmm+ap(ip)*ap(ip)*v*v
         pl=pmm+ap(ip)*v
      endif
      end subroutine labm

      subroutine ubsub(ip,lf)
      ! Moments of particle ip between the incident energies of the
      ! tables tlo (elot) and thi (ehit).  The two tables are brought
      ! to the energy by unit base (ubtab6, ubtab7: the rule of
      ! sixbar, degenerate threshold table included; Kalbach slope at
      ! the incident energy) and their moments are stored at
      ! sub-nodes: each interval is halved until the straight line
      ! between its ends gives the laboratory moments at the midpoint
      ! within tolm5 (at most levm5 levels).  The laboratory moments
      ! of the tables were interpolated lin-lin between the table
      ! energies (Rh-103: 1.7 % of the recoil per reaction at 124 MeV,
      ! tables at 120 and 140 MeV).  (DLA, IAEA, 23 Dec 2026)
      integer::ip,lf
      real(kr)::pa,ca,pb,cb
      call labm(ip,elot,q1lo,qmlo,lf,pa,ca)
      call labm(ip,ehit,q1hi,qmhi,lf,pb,cb)
      lwe(ip,nein(ip))=2
      call ubbis(ip,lf,elot,pa,ca,ehit,pb,cb,1)
      end subroutine ubsub

      recursive subroutine ubbis(ip,lf,ea,pa,ca,eb,pb,cb,lev)
      ! midpoint of (ea,eb) and, where the line is not enough, its two
      ! halves; the sub-nodes are stored in increasing energy
      ! (DLA, IAEA, 23 Dec 2026)
      integer::ip,lf,lev
      real(kr)::ea,pa,ca,eb,pb,cb
      real(kr)::ex,q1,qm,px,cx
      logical::ok,cv
      ex=(ea+eb)/2
      call ubmom(ex,q1,qm,ok)
      if (.not.ok) return
      call labm(ip,ex,q1,qm,lf,px,cx)
      cv=abs(cx-(ca+cb)/2).le.tolm5*cx.and.&
        abs(px-(pa+pb)/2).le.tolm5*max(abs(px),0.01e0_kr*sqrt(cx))
      if (.not.cv.and.lev.lt.levm5)&
        call ubbis(ip,lf,ea,pa,ca,ex,px,cx,lev+1)
      if (nein(ip).lt.nem-1) then
         call store(ip,ex,2,q1,qm,lf)
      else
         lnemw2=.true.
      endif
      if (.not.cv.and.lev.lt.levm5)&
        call ubbis(ip,lf,ex,px,cx,eb,pb,cb,lev+1)
      end subroutine ubbis

      subroutine ubmom(ex,q1,qm,ok)
      ! mean energy q1 and <p mu> qm (frame of the data) at the
      ! incident energy ex between the tables tlo and thi: mixture of
      ! the two tables brought to ex (DLA, IAEA, 23 Dec 2026)
      real(kr)::ex,q1,qm
      logical::ok
      integer::kx
      real(kr)::wx,q1b,qmb
      logical::okb
      wx=(ex-elot)/(ehit-elot)
      ! laws 3 and 5 (13, 15, 23, 25): logarithmic in the incident energy
      if ((mod(lwlo,10).eq.3.or.mod(lwlo,10).eq.5).and.elot.gt.zero)&
        wx=log(ex/elot)/log(ehit/elot)
      okb=.true.
      if (law.eq.7) then
         call ubtab7(tlo,thi,wx,lwlo,u1,u2,kx)
         call mom7(u1,q1,qm,ok)
         if (kx.eq.2) call mom7(u2,q1b,qmb,okb)
      else
         call ubtab6(tlo,thi,wx,lwlo,lang,u1,u2,kx)
         call mom1(u1,ex,q1,qm,ok)
         if (kx.eq.2) call mom1(u2,ex,q1b,qmb,okb)
      endif
      ok=ok.and.okb
      if (ok.and.kx.eq.2) then
         q1=q1+wx*(q1b-q1)
         qm=qm+wx*(qmb-qm)
      endif
      end subroutine ubmom

      subroutine mom1(t,ee,q1,qm,ok)
      ! mean energy q1 and <p mu> qm, in the frame of the data, of the
      ! LAW=1 table t (LIST record) of the particle of mass am; ee is
      ! the incident energy for the Kalbach slope.  Discrete lines and
      ! 8-point Gauss rule in each E' panel with the LEP law (the
      ! integration that was done in line, now also for the tables
      ! brought to an energy between two table energies)
      ! (DLA, IAEA, 23 Dec 2026)
      real(kr)::t(*),ee,q1,qm
      logical::ok
      integer::ndt,nat,npt,nct,jj,iqq
      real(kr)::t0,t1,tm,epx,ff,xa,xb,fa1,fb1,xx,gaa,gbb,agg,gg
      ndt=nint(t(3))
      nat=nint(t(4))
      npt=nint(t(6))
      nct=nat+2
      t0=0
      t1=0
      tm=0
      do jj=1,min(ndt,npt)
         epx=t(6+nct*(jj-1)+1)
         ff=t(6+nct*(jj-1)+2)
         t0=t0+ff
         t1=t1+ff*epx
         tm=tm+gmu(ff,angpar(t,jj,nat,nct),epx,akg(t,jj,nat,nct),ee,nat)&
           *sqrt(2*am*epx)
      enddo
      do jj=ndt+2,npt
         xa=t(6+nct*(jj-2)+1)
         xb=t(6+nct*(jj-1)+1)
         if (xb.le.xa) cycle
         fa1=t(6+nct*(jj-2)+2)
         fb1=t(6+nct*(jj-1)+2)
         gaa=angpar(t,jj-1,nat,nct)
         gbb=gaa
         if (lep.ne.1) gbb=angpar(t,jj,nat,nct)
         do iqq=1,ng8
            xx=(xa+xb)/2+(xb-xa)/2*g8x(iqq)
            agg=akg(t,jj-1,nat,nct)
            if (lep.eq.1) then
               ff=fa1
               gg=gaa
            else
               ff=fa1+(fb1-fa1)*(xx-xa)/(xb-xa)
               gg=gaa+(gbb-gaa)*(xx-xa)/(xb-xa)
               if (agg.ge.zero) agg=agg+(akg(t,jj,nat,nct)-agg)*(xx-xa)/(xb-xa)
            endif
            gg=gmu(ff,gg,xx,agg,ee,nat)
            t0=t0+g8w(iqq)*(xb-xa)/2*ff
            t1=t1+g8w(iqq)*(xb-xa)/2*ff*xx
            tm=tm+g8w(iqq)*(xb-xa)/2*gg*sqrt(2*am*xx)
         enddo
      enddo
      ok=t0.gt.zero
      q1=0
      qm=0
      if (ok) then
         q1=t1/t0
         qm=tm/t0
      endif
      end subroutine mom1

      subroutine mom7(t,q1,qm,ok)
      ! mean energy q1 and <p mu> qm (laboratory) of the LAW=7 table t
      ! (TAB2 and the TAB1 of each cosine) of the particle of mass am:
      ! the integration that was done in line (DLA, IAEA, 23 Dec 2026)
      real(kr)::t(*),q1,qm
      logical::ok
      integer::nmt,lmt,lt,im
      real(kr)::t0,t1,tm,emu,emup,g0,g1,gs,g0p,g1p,gsp
      nmt=nint(t(6))
      lmt=nint(t(8))
      lt=7+2*nint(t(5))
      t0=0
      t1=0
      tm=0
      emup=0
      g0p=0
      g1p=0
      gsp=0
      do im=1,nmt
         emu=t(lt+1)
         call epint(t(lt),g0,g1,gs)
         if (im.gt.1.and.emu.gt.emup) then
            if (lmt.eq.1) then
               t0=t0+g0p*(emu-emup)
               t1=t1+g1p*(emu-emup)
               tm=tm+gsp*(emu*emu-emup*emup)/2
            else
               t0=t0+(g0p+g0)*(emu-emup)/2
               t1=t1+(g1p+g1)*(emu-emup)/2
               tm=tm+(emu-emup)*(gsp*(2*emup+emu)+gs*(emup+2*emu))/6
            endif
         endif
         emup=emu
         g0p=g0
         g1p=g1
         gsp=gs
         lt=lt+6+2*nint(t(lt+4))+2*nint(t(lt+5))
      enddo
      ok=t0.gt.zero
      q1=0
      qm=0
      if (ok) then
         q1=t1/t0
         qm=sqrt(2*am)*tm/t0
      endif
      end subroutine mom7

      subroutine epint(tb,h0,h1,hs)
      ! integrals of f, E' f and sqrt(E') f over a TAB1 f(E') in tb
      ! (8-point Gauss rule per panel, interpolation laws of the
      ! record; log laws approximated by linear interpolation) (DLA, IAEA)
      real(kr)::tb(*),h0,h1,hs,xa,xb,ya,yb,xx,ff
      integer::nrx,npx,jj,kr2,lwx,iqq
      h0=0
      h1=0
      hs=0
      nrx=nint(tb(5))
      npx=nint(tb(6))
      do jj=2,npx
         xa=tb(6+2*nrx+2*jj-3)
         ya=tb(6+2*nrx+2*jj-2)
         xb=tb(6+2*nrx+2*jj-1)
         yb=tb(6+2*nrx+2*jj)
         if (xb.le.xa) cycle
         lwx=2
         do kr2=nrx,1,-1
            if (jj.le.nint(tb(5+2*kr2))) lwx=nint(tb(6+2*kr2))
         enddo
         do iqq=1,ng8
            xx=(xa+xb)/2+(xb-xa)/2*g8x(iqq)
            if (lwx.eq.1) then
               ff=ya
            else
               ff=ya+(yb-ya)*(xx-xa)/(xb-xa)
            endif
            h0=h0+g8w(iqq)*(xb-xa)/2*ff
            h1=h1+g8w(iqq)*(xb-xa)/2*ff*xx
            hs=hs+g8w(iqq)*(xb-xa)/2*ff*sqrt(xx)
         enddo
      enddo
      end subroutine epint

      real(kr) function angpar(t,jj,nat,nct)
      ! angular parameter of point jj of the table t (as in oprtab)
      real(kr)::t(*)
      integer::jj,nat,nct,ia,lt,nmp,lb
      real(kr)::u1a,u2a,v1,v2,sn,s1m
      lb=6+nct*(jj-1)
      angpar=0
      if (nat.lt.1) return
      if (lang.eq.1.or.lang.eq.2) then
         angpar=t(lb+3)
      else if (lang.ge.11.and.lang.le.15) then
         lt=lang-10
         nmp=nat/2
         sn=0
         s1m=0
         do ia=1,nmp-1
            u1a=t(lb+2+2*ia-1)
            v1=t(lb+2+2*ia)
            u2a=t(lb+2+2*ia+1)
            v2=t(lb+2+2*ia+2)
            if (u2a.le.u1a) cycle
            if (lt.eq.1) then
               sn=sn+v1*(u2a-u1a)
               s1m=s1m+v1*(u2a*u2a-u1a*u1a)/2
            else
               sn=sn+(v1+v2)*(u2a-u1a)/2
               s1m=s1m+(u2a-u1a)*(v1*(2*u1a+u2a)+v2*(u1a+2*u2a))/6
            endif
         enddo
         if (sn.gt.zero) angpar=s1m/sn
      endif
      end function angpar

      real(kr) function akg(t,jj,nat,nct)
      ! Kalbach slope a given in the file at point jj of the table t
      ! (LANG=2, NA=2, ENDF-102 6.2.3.2); -1 when it is computed
      ! (DLA, IAEA, 22 Dec 2026)
      real(kr)::t(*)
      integer::jj,nat,nct
      akg=-1
      if (lang.eq.2.and.nat.ge.2) akg=t(6+nct*(jj-1)+4)
      end function akg

      real(kr) function gmu(ff,par,xe,ag,ee,nat)
      ! f*<mu> from the distribution value ff and the angular parameter;
      ! ee is the incident energy for the Kalbach slope
      real(kr)::ff,par,xe,ag,ee,a,tt
      integer::nat
      gmu=0
      if (nat.lt.1) return
      if (lang.eq.1) then
         gmu=par
      else if (lang.eq.2) then
         ! slope a given in the file (NA=2) when ag>=0 (DLA, IAEA, 22 Dec 2026)
         if (ag.ge.0) then
            a=ag
         else
            a=bacha(1,izap,izat,ee,xe)
         endif
         if (a.gt.1.e-6_kr) then
            gmu=ff*par*(1/tanh(a)-1/a)
         else
            gmu=ff*par*a/3
         endif
      else if (lang.ge.11.and.lang.le.15) then
         gmu=ff*par
      endif
      tt=0
      if (ff.gt.zero) tt=gmu/ff
      if (tt.gt.1) gmu=ff
      if (tt.lt.-1) gmu=-ff
      end function gmu

      real(kr) function yint(ip,ee)
      ! yield of light particle ip (laws of the record) (DLA, IAEA)
      integer::ip,jj,lr,lwy
      real(kr)::ee
      yint=0
      if (ny(ip).lt.1) return
      if (ee.lt.yx(ip,1).or.ee.gt.yx(ip,ny(ip))) return
      yint=yy(ip,ny(ip))
      if (ee.ge.yx(ip,ny(ip))) return
      ! strict test: at a discontinuity the value above is used
      do jj=2,ny(ip)
         if (ee.lt.yx(ip,jj)) then
            lwy=2
            do lr=nry(ip),1,-1
               if (jj.le.nby(ip,lr)) lwy=iny(ip,lr)
            enddo
            if (yx(ip,jj).gt.yx(ip,jj-1)) then
               call terp1(yx(ip,jj-1),yy(ip,jj-1),yx(ip,jj),yy(ip,jj),&
                 ee,yint,lwy)
            else
               yint=yy(ip,jj)
            endif
            return
         endif
      enddo
      end function yint

      subroutine addg5(x)
      ! add x to the sorted grid ec5 (above the threshold, no
      ! duplicates) (DLA, IAEA, 18 Dec 2026)
      real(kr)::x
      integer::lo,hi,mid,jj
      if (x.lt.thr) return
      lo=1
      hi=nc5
      do while (lo.le.hi)
         mid=(lo+hi)/2
         if (abs(ec5(mid)-x).le.1.e-9_kr*x) return
         if (ec5(mid).lt.x) then
            lo=mid+1
         else
            hi=mid-1
         endif
      enddo
      if (nc5.ge.ncmax5) then
         lfull5=.true.
         return
      endif
      do jj=nc5,lo,-1
         ec5(jj+1)=ec5(jj)
      enddo
      ec5(lo)=x
      nc5=nc5+1
      return
      end subroutine addg5

      real(kr) function yres5(kr5,ee)
      ! yield of residual kr5 (laws of the record) (DLA, IAEA)
      integer::kr5,jj,lr,lwy,io
      real(kr)::ee
      yres5=0
      io=ioff(kr5)
      if (nyr(kr5).lt.1) return
      if (ee.lt.pool(io+1).or.ee.gt.pool(io+2*nyr(kr5)-1)) return
      ! strict test: at a discontinuity the value above is used
      do jj=2,nyr(kr5)
         if (ee.lt.pool(io+2*jj-1)) then
            lwy=2
            do lr=nrrr(kr5),1,-1
               if (jj.le.nbr(kr5,lr)) lwy=inr(kr5,lr)
            enddo
            if (pool(io+2*jj-1).gt.pool(io+2*jj-3)) then
               call terp1(pool(io+2*jj-3),pool(io+2*jj-2),&
                 pool(io+2*jj-1),pool(io+2*jj),ee,yres5,lwy)
            else
               yres5=pool(io+2*jj)
            endif
            return
         endif
      enddo
      yres5=pool(io+2*nyr(kr5))
      end function yres5

      subroutine mint(ip,ee,av,cv2)
      ! moments <p mu> (av) and <p**2> (cv2) of particle ip at ee
      integer::ip,jj,lww
      real(kr)::ee,av,cv2
      av=pmu(ip,1)
      cv2=p2(ip,1)
      ! strict tests: at a repeated incident energy (two tables at the
      ! same energy, a step) the moments are those of the second table,
      ! the upper side, as the yields (yint, yres5) and sixbar; the
      ! first one was taken: Au-197 at 30 MeV, the placeholder table
      ! with the yields of the real one, mt301 +14 % and mt444 +89 % at
      ! that node (DLA, IAEA, 24 Dec 2026)
      if (nein(ip).le.1.or.ee.lt.ein(ip,1)) return
      av=pmu(ip,nein(ip))
      cv2=p2(ip,nein(ip))
      if (ee.ge.ein(ip,nein(ip))) return
      do jj=2,nein(ip)
         if (ee.lt.ein(ip,jj)) then
            lww=lwe(ip,jj-1)
            if ((lww.eq.4.or.lww.eq.5).and.pmu(ip,jj-1)*pmu(ip,jj).le.zero)&
              lww=lww-2
            if (lww.lt.1.or.lww.gt.5) lww=2
            call terp1(ein(ip,jj-1),pmu(ip,jj-1),ein(ip,jj),pmu(ip,jj),&
              ee,av,lww)
            lww=lwe(ip,jj-1)
            if (lww.lt.1.or.lww.gt.5) lww=2
            call terp1(ein(ip,jj-1),p2(ip,jj-1),ein(ip,jj),p2(ip,jj),&
              ee,cv2,lww)
            return
         endif
      enddo
      end subroutine mint

      real(kr) function dnc(am5,zr)
      ! mean damage energy of a residual (mass am5, charge zr) with the
      ! displaced gaussian momentum distribution (pd, sg2, pr2) (DLA, IAEA)
      real(kr)::am5,zr,s,plo,phi,pp,w,ff,sn,dum,pa
      real(kr),parameter::rtp=2.506628274631e0_kr
      dnc=0
      dum=df(zero,zr,am5,zt,awr)
      if (sg2.le.tiny*pr2) then
         dnc=df(pd*pd/(2*am5),zr,am5,zt,awr)
         return
      endif
      s=sqrt(sg2)
      ! the distribution of |p| depends on |pd|: a negative drift
      ! (the light particles carry more forward momentum than the
      ! neutron brings) was taken as a maxwellian on 0..pd+8s, which
      ! lost the drift and cut the tail (DLA, IAEA, 18 Dec 2026)
      pa=abs(pd)
      plo=pa-8*s
      if (plo.lt.zero) plo=0
      phi=pa+8*s
      sn=0
      do iq=1,64
         pp=(plo+phi)/2+(phi-plo)/2*g64x(iq)
         w=g64w(iq)*(phi-plo)/2
         if (pa.gt.tiny*s) then
            ff=pp/(pa*s*rtp)*(exp(-(pp-pa)**2/(2*sg2))&
              -exp(-(pp+pa)**2/(2*sg2)))
         else
            ff=2*pp*pp/(s**3*rtp)*exp(-pp*pp/(2*sg2))
         endif
         sn=sn+w*ff
         dnc=dnc+w*ff*df(pp*pp/(2*am5),zr,am5,zt,awr)
      enddo
      if (sn.gt.zero) dnc=dnc/sn
      end function dnc

   end subroutine mt5tab

   subroutine sortu(a,n)
   !-------------------------------------------------------------------
   ! Sort a(1:n) in increasing order and remove duplicates.
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   integer::n
   real(kr)::a(*)
   integer::i,j,m
   real(kr)::t
   do i=2,n
      t=a(i)
      j=i-1
      do while (j.ge.1)
         if (a(j).le.t) exit
         a(j+1)=a(j)
         j=j-1
      enddo
      a(j+1)=t
   enddo
   m=0
   do i=1,n
      if (m.eq.0) then
         m=1
         a(1)=a(i)
      else if (a(i).gt.a(m)*(1+1.e-9_kr)) then
         m=m+1
         a(m)=a(i)
      endif
   enddo
   n=m
   return
   end subroutine sortu

   real(kr) function mt5dm(e)
   !-------------------------------------------------------------------
   ! Damage per mt5 event of the residuals without distribution
   ! (table of mt5tab, linear interpolation).
   ! (DLA, IAEA, 6 Oct 2026)
   !-------------------------------------------------------------------
   real(kr)::e
   mt5dm=t5int(e,d5t)
   return
   end function mt5dm

   real(kr) function mt5hm(e)
   !-------------------------------------------------------------------
   ! Kinetic energy per mt5 event of the residuals without
   ! distribution.
   ! (DLA, IAEA, 6 Oct 2026)
   !-------------------------------------------------------------------
   real(kr)::e
   mt5hm=t5int(e,h5t)
   return
   end function mt5hm

   real(kr) function t5int(e,t)
   real(kr)::e,t(*)
   integer::j,jlo,jhi
   t5int=0
   if (n5t.le.0) return
   ! relative tolerance at the ends of the table (the pendf
   ! energy is rounded with sigfig and may exceed the last table energy
   ! by 1e-15, which gave zero at the last energy, e.g. 150 MeV)
   ! (DLA, IAEA, Oct 2026)
   if (e.lt.e5t(1)*(1-1.e-9_kr).or.e.gt.e5t(n5t)*(1+1.e-9_kr)) return
   if (e.ge.e5t(n5t)) then
      t5int=t(n5t)
      return
   endif
   if (e.le.e5t(1)) then
      t5int=t(1)
      return
   endif
   if (n5t.eq.1) then
      t5int=t(1)
      return
   endif
   ! binary search (the table has every node of the grid above the
   ! mt5 threshold: the linear search was quadratic) (DLA, IAEA,
   ! 22 Dec 2026)
   jlo=1
   jhi=n5t
   do while (jhi-jlo.gt.1)
      j=(jlo+jhi)/2
      if (e.le.e5t(j)) then
         jhi=j
      else
         jlo=j
      endif
   enddo
   t5int=t(jlo)+(t(jhi)-t(jlo))*(e-e5t(jlo))/(e5t(jhi)-e5t(jlo))
   return
   end function t5int

   subroutine addgr(e)
   !-------------------------------------------------------------------
   ! Store a node of the grid of the pendf tape (energy as nheat uses
   ! it, 9 digits) for the recoil table of mt5tab.
   ! (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   ! internals
   real(kr),dimension(:),allocatable::tmp

   if (.not.allocated(egr)) allocate(egr(100000))
   if (ngr.ge.size(egr)) then
      allocate(tmp(2*size(egr)))
      tmp(1:ngr)=egr(1:ngr)
      call move_alloc(tmp,egr)
   endif
   ngr=ngr+1
   egr(ngr)=sigfig(e,9,0)
   return
   end subroutine addgr

   subroutine qacc(nn,c,sig)
   !-------------------------------------------------------------------
   ! Model between computed nodes (tolgr>0).  Called at every node nn
   ! of a pass of nheat or gheat over the grid (one reaction, one
   ! product of File 6, one photon subsection) with the record c after
   ! the pass, the record before it in cbq, the contributions to the
   ! test quantities in dtq and the cross section sig of the pass at
   ! the node (0: nothing added).  The contribution per barn of the
   ! pass to every column, g, and the cross section are linear between
   ! two computed nodes; their product leaves the straight line by
   ! -(sig2-sig1)(g2-g1) t (1-t): the factor is summed in qmod (and
   ! qtq) for the interval that ends at nn.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::nn
   real(kr)::c(*),sig
   ! internals
   integer::k
   real(kr)::g(ncrec),gt(ntq),ds
   real(kr),parameter::zero=0

   if (.not.lqm) return
   if (nn.eq.1) spq=0
   if (sig.gt.zero) then
      do k=2,nqc
         g(k)=(c(k)-cbq(k))/sig
      enddo
      do k=1,ntq
         gt(k)=dtq(k)/sig
         tqv(k,nn)=tqv(k,nn)+dtq(k)
      enddo
      if (spq.gt.zero.and.npq.eq.nn-1) then
         ds=sig-spq
         do k=2,nqc
            qmod(k,nn)=qmod(k,nn)+ds*(g(k)-gpq(k))
         enddo
         do k=1,ntq
            qtq(k,nn)=qtq(k,nn)+ds*(gt(k)-gpt(k))
         enddo
      endif
      gpq(2:nqc)=g(2:nqc)
      gpt=gt
      spq=sig
      npq=nn
   else
      spq=0
   endif
   dtq=0
   return
   end subroutine qacc

   subroutine tqacc(mtd,icon,irec,izap,yld,ebar,y,h)
   !-------------------------------------------------------------------
   ! Contribution of a reaction at a node to the test quantities of
   ! the selection of nodes (dtq): production of photons and of p, d,
   ! t, he3, alpha and energy carried by these.  File 6 (icon<0): yield
   ! times cross section and mean energy of the product.  Reactions
   ! without File 6 that emit one of them (mt103-107, their levels,
   ! mt28, 32, 33, 34, 22): the cross section and, as energy, that of
   ! the particle for the levels (disbar) and the local heating of
   ! the reaction (particle and recoil) for the others.  They are
   ! only used to place nodes.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mtd,icon,irec,izap
   real(kr)::yld,ebar,y,h
   ! internals
   integer::j
   real(kr),parameter::zero=0

   if (.not.lqm) return
   if ((mtd.ge.18.and.mtd.le.21).or.mtd.eq.38) return
   j=0
   if (icon.lt.0) then
      if (irec.gt.0) return
      if (yld.le.zero) return
      if (izap.eq.0) then
         dtq(1)=dtq(1)+yld*y
         return
      endif
      if (izap.eq.1001) j=1
      if (izap.eq.1002) j=2
      if (izap.eq.1003) j=3
      if (izap.eq.2003) j=4
      if (izap.eq.2004) j=5
      if (j.eq.0) return
      dtq(1+j)=dtq(1+j)+yld*y
      ! energy of the particle as acer forms it: mean energy lin-lin
      ! between the incident energies of the tables (DLA, IAEA, 23 Dec 2026)
      if (ebl6.ge.zero) then
         dtq(6+j)=dtq(6+j)+ebl6*yld*y
      else if (ebar.gt.zero) then
         dtq(6+j)=dtq(6+j)+ebar*yld*y
      endif
   else
      if (mtd.eq.103.or.(mtd.ge.600.and.mtd.le.649).or.mtd.eq.28) j=1
      if (mtd.eq.104.or.(mtd.ge.650.and.mtd.le.699).or.mtd.eq.32) j=2
      if (mtd.eq.105.or.(mtd.ge.700.and.mtd.le.749).or.mtd.eq.33) j=3
      if (mtd.eq.106.or.(mtd.ge.750.and.mtd.le.799).or.mtd.eq.34) j=4
      if (mtd.eq.107.or.(mtd.ge.800.and.mtd.le.849).or.mtd.eq.22) j=5
      if (j.eq.0) return
      dtq(1+j)=dtq(1+j)+y
      if (icon.eq.1.and.mtd.ge.600.and.mtd.le.849) then
         ! level: mean energy of the particle from the angular
         ! distribution of the file (ecpl of disbar), as acer takes it
         dtq(6+j)=dtq(6+j)+ecpl*y
      else
         dtq(6+j)=dtq(6+j)+h
      endif
   endif
   return
   end subroutine tqacc

   subroutine hpas2(iold,inew,nscr,nend4,nend6,local)
   !-------------------------------------------------------------------
   ! Second pass of the common grid (tolgr>0).  The nodes of the model
   ! added by hsel (kgr=3) carry the value of the model in every column
   ! of their records, so the sections written there, the partials
   ! requested by the user included, were not a calculation.  Here
   ! heatr computes at these nodes: nheat and gheat run once more on a
   ! grid made of the nodes of the model (and the last node of the
   ! grid, which closes it), and the computed records replace those of
   ! the model.  Every value written by hout is then a
   ! calculation (with the kkerma rules applied node by node, as
   ! always); the model only places the nodes.  The listing of the
   ! second pass (messages and tables that the first pass has printed)
   ! goes to a scratch unit; an error still reaches the listing and the
   ! terminal (nsysr, nsyer of mainio).  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso,nsyse,nsysr,nsyer
   use util   ! provides openz,closz,repoz,loada,finda,timer,error
   use endf   ! provides endf routines and variables
   ! externals
   integer::iold,inew,nscr,nend4,nend6,local
   ! internals
   integer::npkk,n,m,nm,nef,it,io2,in2,nlis,nb,nw,isave,ngrs
   logical::lqs
   real(kr)::time1,time2,dmx,edmx,d
   real(kr)::c(ncrec),c2(ncrec)
   real(kr),dimension(:),allocatable::buf,buf2,bufn,scr,egs
   real(kr),parameter::zero=0
   real(kr),parameter::small=1.e-8_kr

   nm=0
   do n=1,ne
      if (kgr(n).eq.3) nm=nm+1
   enddo
   if (nm.eq.0) return
   call timer(time1)
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   npkk=npkk+nk9+na9+nb9
   if (mgam.gt.0) npkk=npkk+3
   if (mgam.eq.0.and.i6.gt.0) npkk=npkk+1
   allocate(buf(nbuf))
   allocate(buf2(nbuf))
   allocate(bufn(nbuf))
   allocate(scr(npage+50))

   !--records of the nodes of the model, zeroed, on their own units;
   !--these nodes are the grid of mt5tab for this pass
   io2=18
   in2=19
   call openz(-io2,1)
   call openz(-in2,1)
   ngrs=ngr
   allocate(egs(max(ngrs,1)))
   if (ngrs.gt.0) egs(1:ngrs)=egr(1:ngrs)
   ngr=0
   m=0
   do n=1,ne
      if (kgr(n).ne.3) cycle
      m=m+1
      c(1:npkk)=0
      c(1)=egt(n)
      call addgr(egt(n))
      call loada(m,c,npkk,io2,buf2,nbuf)
   enddo
   ! the last node of the grid closes the grid of this pass: nheat and
   ! gheat read every section and every table of the evaluation to
   ! its end, as in the first pass (its record is not used)
   c(1:npkk)=0
   c(1)=egt(ne)
   call addgr(egt(ne))
   call loada(-(nm+1),c,npkk,io2,buf2,nbuf)

   !--nheat and gheat on this grid, their listing to a scratch unit
   nef=ne
   ne=nm+1
   lqs=lqm
   lqm=.false.
   lpas2=.true.
   nlis=16
   call openz(nlis,1)
   nsysr=nsyso
   nsyer=nsyse
   nsyso=nlis
   nsyse=nlis
   ! the tapes as hinit leaves them for the first pass: the pendf
   ! tape after mt1, the endf tape and its scratch copies rewound
   ! (gheat looks for the first photon section from the position of
   ! nscr)
   call findf(matd,3,1,nin)
   call contio(nin,0,0,scr,nb,nw)
   call tosend(nin,0,0,scr)
   call repoz(nendf)
   call repoz(nend4)
   call repoz(nend6)
   call repoz(nscr)
   call nheat(io2,in2,nscr,nend4,nend6,local)
   if (mgam.gt.0.and.mgam.ne.10.and.local.eq.0) then
      call repoz(nscr)
      call gheat(io2,in2,nscr)
   endif
   nsyso=nsysr
   nsyse=nsyer
   nsysr=0
   nsyer=0
   call closz(nlis)
   ne=nef
   lqm=lqs
   lpas2=.false.
   ngr=ngrs
   if (ngrs.gt.0) egr(1:ngrs)=egs(1:ngrs)

   !--the computed records replace those of the model
   dmx=0
   edmx=0
   m=0
   do n=1,ne
      call finda(n,c,npkk,iold,buf,nbuf)
      if (kgr(n).eq.3) then
         m=m+1
         call finda(m,c2,npkk,io2,buf2,nbuf)
         if (abs(c2(1)-c(1)).gt.small*c(1)) call error('hpas2',&
           'nodes of the second pass out of step',' ')
         if (c2(2).ne.zero) then
            d=abs(c(2)/c2(2)-1)
            if (d.gt.dmx) then
               dmx=d
               edmx=c(1)
            endif
         endif
         c(2:npkk)=c2(2:npkk)
      endif
      it=n
      if (n.eq.ne) it=-it
      call loada(it,c,npkk,inew,bufn,nbuf)
   enddo
   isave=iold
   iold=inew
   inew=isave
   call closz(-io2)
   call closz(-in2)
   call timer(time2)
   write(nsyso,'(/&
     &'' common grid, second pass: nodes of the model computed '',i8/&
     &''   largest change of the mt301 balance  '',1p,e10.2,&
     &'' at '',e12.5,'' ev''/&
     &''   time of the second pass ............ '',0p,f9.1,''s'')')&
     nm,dmx,edmx,time2-time1
   deallocate(buf,buf2,bufn,scr,egs)
   return
   end subroutine hpas2

   subroutine hfin(c,npkk,t,f)
   !-------------------------------------------------------------------
   ! Values tested in the selection of nodes for the record c and the
   ! test quantities t of a node: f(1) mt301, f(2) mt443 and f(3) mt444
   ! (zero if not requested) as hout will write them (kkerma rules),
   ! f(4:3+ntq) the test quantities.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::npkk
   real(kr)::c(*),t(ntq),f(3+ntq)
   ! internals
   integer::i,i443,i444
   real(kr)::cc(ncrec)

   cc(1:npkk)=c(1:npkk)
   i443=0
   i444=0
   do i=3,npk
      if (mtp(i).eq.443) i443=i
      if (mtp(i).eq.444) i444=i
   enddo
   if (kkerma.ge.2) call kcons2(cc)
   if (kkerma.eq.3) call kcons3(cc,1)
   f(1)=cc(2)
   if (kkerma.eq.1.and.i443.gt.0) f(1)=cc(i443)
   f(2)=0
   f(3)=0
   if (i443.gt.0) f(2)=cc(i443)
   if (i444.gt.0) f(3)=cc(i444)
   f(4:3+ntq)=t(1:ntq)
   return
   end subroutine hfin

   subroutine hsel(iold,inew)
   !-------------------------------------------------------------------
   ! Selection of the nodes of the common grid (tolgr>0), after nheat
   ! and gheat and before hout.  The records hold the nodes of the
   ! pendf tape and the candidates (hcand), all computed.  The nodes of
   ! the tape are kept.  Tested: mt301, mt443 and mt444 as hout writes
   ! them, the photon production and the production and energy of p,
   ! d, t, he3 and alpha; mt301 and the particle energies also as acer
   ! stores them (per collision: the value over the total cross
   ! section is interpolated and multiplied by the total).  The
   ! tolerance is relative to the value, with a floor of 1e-6 of the
   ! largest value of the quantity (mt301: also a tenth of mt443,
   ! where the balance crosses zero).
   !  1. Between two nodes of the tape the candidates are thinned: from
   !     a kept node the farthest candidate is taken for which the
   !     straight line reproduces, within the tolerance, every node
   !     skipped and the value of the model (qacc) in the middle of
   !     every interval between computed nodes.
   !  2. Between two adjacent computed nodes that are kept (the narrow
   !     intervals of the tape, where there are no candidates) the
   !     model is the reference: the interval is halved, with a node
   !     that carries the value of the model, while the middle is off.
   ! The two sides of a step (interval below wstep) are not touched.
   ! The records of the new grid replace the old ones; egt, kgr and ne
   ! are updated (kgr=3: node of the model).  (DLA, IAEA, 23 Dec 2026)
   ! The records of the nodes of the model are then replaced by a
   ! calculation of heatr at those nodes (hpas2).
   ! Parabola of three nodes: the model takes the contribution per barn
   ! of a pass as linear between computed nodes; just above the onset
   ! of a particle its energy per reaction (yield x mean energy) is
   ! not, and its heating per collision was off by 1-2 tolerances with
   ! every candidate kept (FENDL-3.2d C-12 tritons +1.1 % at 22.1 MeV).
   ! Where three consecutive computed nodes lie between two nodes of
   ! the tape or energies of the evaluation (the middle one is a point
   ! of the subdivision, kgr=1) the second divided differences of the
   ! columns and of the test quantities give the curvature; it is taken
   ! at the middle of each interval (between the two stencils, or
   ! extrapolated in the first and last interval of the segment: exact
   ! for a cubic, cross section x yield x mean energy) and replaces the
   ! one of the model in the reference and in the nodes that carry it.
   ! If the parabola leaves the range of the two ends of the interval
   ! the model is kept.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides loada,finda,sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::iold,inew
   ! internals
   integer::npkk,nf,n,j,k,ia,jb,m,n0,n1,nnew,nmod,nck,ncnd,nb,nw,idis
   integer::isave,ntop,id,nm,nmx
   integer,parameter::dmax=8
   integer,parameter::nsmax=64
   real(kr)::e,enext,s,t0,t1,tm,em,e0,e1,de,s0,s1,sm
   real(kr)::f0(3+ntq),f1(3+ntq),f2(3+ntq),c(ncrec),tt(ntq)
   real(kr)::stk(2,nsmax),tmod(2**dmax)
   integer::dstk(nsmax)
   logical::ok
   real(kr)::flr(3+ntq)
   logical::lact(3+ntq)
   real(kr),dimension(:,:),allocatable::r,f,fm,rnew
   real(kr),dimension(:),allocatable::st,buf,scr,eo,rm
   integer,dimension(:),allocatable::ko
   logical,dimension(:),allocatable::keep,lmid
   ! parabola of three nodes (DLA, IAEA, 23 Dec 2026)
   integer::i1,i2,npar,nrej
   real(kr)::xa,xb,xc,xm,wq,h2,d
   real(kr),dimension(:,:),allocatable::dsr,dst,kpr,kpt
   real(kr),dimension(:),allocatable::xcs
   logical,dimension(:),allocatable::lst,lpar
   real(kr),parameter::zero=0
   real(kr),parameter::half=0.5e0_kr
   real(kr),parameter::eps=3.e-9_kr

   nf=3+ntq
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   npkk=npkk+nk9+na9+nb9
   if (mgam.gt.0) npkk=npkk+3
   if (mgam.eq.0.and.i6.gt.0) npkk=npkk+1

   !--records and total cross section at the nodes
   allocate(r(npkk,ne))
   allocate(f(nf,ne))
   allocate(fm(nf,ne))
   allocate(st(ne))
   allocate(keep(ne))
   allocate(lmid(ne))
   allocate(buf(nbuf))
   allocate(scr(npage+50))
   do n=1,ne
      call finda(n,c,npkk,iold,buf,nbuf)
      r(1:npkk,n)=c(1:npkk)
   enddo
   call findf(matd,3,1,nin)
   call contio(nin,0,0,scr,nb,nw)
   e=0
   call gety1(e,enext,idis,s,nin,scr)
   do n=1,ne
      e=r(1,n)
      call gety1(e,enext,idis,s,nin,scr)
      st(n)=s
   enddo

   !--values tested at the nodes and, from the model, in the middle
   !--of the intervals
   do n=1,ne
      call hfin(r(1,n),npkk,tqv(1,n),f(1,n))
   enddo
   do j=1,nf
      flr(j)=0
      do n=1,ne
         if (abs(f(j,n)).gt.flr(j)) flr(j)=abs(f(j,n))
      enddo
      lact(j)=flr(j).gt.zero
      flr(j)=1.e-6_kr*flr(j)
   enddo

   !--parabola of three nodes: second divided differences at the
   !--points of the subdivision (their two neighbours are in the same
   !--interval between nodes of the tape or energies of the evaluation)
   allocate(lst(ne))
   allocate(lpar(ne))
   allocate(xcs(ne))
   allocate(dsr(npkk,ne))
   allocate(dst(ntq,ne))
   allocate(kpr(npkk,ne))
   allocate(kpt(ntq,ne))
   lst=.false.
   lpar=.false.
   do n=2,ne-1
      if (kgr(n).ne.1) cycle
      xa=r(1,n-1)
      xb=r(1,n)
      xc=r(1,n+1)
      if (xb.le.xa*(1+wstep).or.xc.le.xb*(1+wstep)) cycle
      lst(n)=.true.
      xcs(n)=(xa+xb+xc)/3
      do k=2,npkk
         dsr(k,n)=((r(k,n+1)-r(k,n))/(xc-xb)&
           -(r(k,n)-r(k,n-1))/(xb-xa))/(xc-xa)
      enddo
      do k=1,ntq
         dst(k,n)=((tqv(k,n+1)-tqv(k,n))/(xc-xb)&
           -(tqv(k,n)-tqv(k,n-1))/(xb-xa))/(xc-xa)
      enddo
   enddo
   !--curvature at the middle of every interval with a stencil
   npar=0
   nrej=0
   do n=1,ne-1
      if (r(1,n+1).le.r(1,n)*(1+wstep)) cycle
      i1=0
      i2=0
      if (lst(n).and.lst(n+1)) then
         i1=n
         i2=n+1
      else if (lst(n+1)) then
         i1=n+1
         if (n+2.le.ne) then
            if (lst(n+2)) i2=n+2
         endif
      else if (lst(n)) then
         i1=n
         if (n.ge.2) then
            if (lst(n-1)) i2=n-1
         endif
      endif
      if (i1.eq.0) cycle
      xm=(r(1,n)+r(1,n+1))/2
      wq=0
      if (i2.ne.0) wq=(xm-xcs(i1))/(xcs(i2)-xcs(i1))
      h2=(r(1,n+1)-r(1,n))**2
      c(1)=xm
      do k=2,npkk
         d=dsr(k,i1)
         if (i2.ne.0) d=d+wq*(dsr(k,i2)-dsr(k,i1))
         kpr(k,n)=d*h2
         c(k)=(r(k,n)+r(k,n+1))/2-kpr(k,n)/4
      enddo
      do k=1,ntq
         d=dst(k,i1)
         if (i2.ne.0) d=d+wq*(dst(k,i2)-dst(k,i1))
         kpt(k,n)=d*h2
         tt(k)=(tqv(k,n)+tqv(k,n+1))/2-kpt(k,n)/4
      enddo
      ! the parabola must stay in the range of the two ends
      call hfin(c,npkk,tt,f2)
      ok=.true.
      do j=1,nf
         if (.not.lact(j)) cycle
         s=(f(j,n)+f(j,n+1))/2
         if (abs(f2(j)-s).gt.abs(f(j,n+1)-f(j,n))/2&
           +tolgr*max(abs(s),flr(j))) ok=.false.
      enddo
      if (ok) then
         lpar(n)=.true.
         npar=npar+1
      else
         nrej=nrej+1
      endif
   enddo

   lmid=.false.
   do n=1,ne-1
      if (r(1,n+1).gt.r(1,n)*(1+wstep)) then
         lmid(n)=.true.
         call hmodel(n,half,c,tt)
         call hfin(c,npkk,tt,fm(1,n))
      endif
   enddo

   !--1. candidates between two nodes of the tape
   keep=.false.
   ncnd=0
   n0=1
   keep(1)=.true.
   do while (n0.lt.ne)
      n1=n0+1
      do while (kgr(n1).ne.0.and.kgr(n1).ne.4)
         n1=n1+1
      enddo
      keep(n1)=.true.
      ncnd=ncnd+n1-n0-1
      ia=n0
      do while (ia.lt.n1-1)
         jb=ia+1
         do j=ia+2,n1
            ok=.true.
            de=r(1,j)-r(1,ia)
            do m=ia+1,j-1
               s=(r(1,m)-r(1,ia))/de
               if (.not.oktol(f(1,ia),st(ia),f(1,j),st(j),f(1,m),st(m),&
                 s)) then
                  ok=.false.
                  exit
               endif
            enddo
            if (ok) then
               do m=ia,j-1
                  if (.not.lmid(m)) cycle
                  s=((r(1,m)+r(1,m+1))/2-r(1,ia))/de
                  if (.not.oktol(f(1,ia),st(ia),f(1,j),st(j),fm(1,m),&
                    (st(m)+st(m+1))/2,s)) then
                     ok=.false.
                     exit
                  endif
               enddo
            endif
            if (.not.ok) exit
            jb=j
         enddo
         keep(jb)=.true.
         ia=jb
      enddo
      n0=n1
   enddo
   nck=0
   do n=1,ne
      if (keep(n).and.kgr(n).ne.0) nck=nck+1
   enddo

   !--2. nodes of the model between adjacent computed nodes; the new
   !--records are written as they are found
   nmx=ne+ne/2+1000
   allocate(eo(nmx))
   allocate(ko(nmx))
   allocate(rm(npkk))
   nnew=0
   nmod=0
   do n=1,ne
      if (.not.keep(n)) cycle
      call addrec(r(1,n),kgr(n))
      if (n.eq.ne) exit
      if (.not.keep(n+1).or..not.lmid(n)) cycle
      ! halving of the interval (n,n+1) while its middle is off
      e0=r(1,n)
      e1=r(1,n+1)
      nm=0
      ntop=1
      stk(1,1)=0
      stk(2,1)=1
      dstk(1)=0
      do while (ntop.gt.0)
         t0=stk(1,ntop)
         t1=stk(2,ntop)
         id=dstk(ntop)
         ntop=ntop-1
         em=e0+(t0+t1)/2*(e1-e0)
         em=eprt(em,0)
         tm=(em-e0)/(e1-e0)
         if (tm.le.t0+eps.or.tm.ge.t1-eps) cycle
         if (em.le.(e0+t0*(e1-e0))*(1+eps)) cycle
         if (em.ge.(e0+t1*(e1-e0))*(1-eps)) cycle
         call hmodel(n,t0,c,tt)
         call hfin(c,npkk,tt,f0)
         call hmodel(n,t1,c,tt)
         call hfin(c,npkk,tt,f1)
         call hmodel(n,tm,c,tt)
         call hfin(c,npkk,tt,f2)
         s0=st(n)+t0*(st(n+1)-st(n))
         s1=st(n)+t1*(st(n+1)-st(n))
         sm=st(n)+tm*(st(n+1)-st(n))
         if (oktol(f0,s0,f1,s1,f2,sm,(tm-t0)/(t1-t0))) cycle
         nm=nm+1
         tmod(nm)=tm
         if (id.lt.dmax-1.and.ntop+2.le.nsmax.and.nm.lt.2**dmax-1) then
            ntop=ntop+1
            stk(1,ntop)=t0
            stk(2,ntop)=tm
            dstk(ntop)=id+1
            ntop=ntop+1
            stk(1,ntop)=tm
            stk(2,ntop)=t1
            dstk(ntop)=id+1
         endif
      enddo
      ! in increasing order
      do j=2,nm
         tm=tmod(j)
         k=j-1
         do while (k.ge.1)
            if (tmod(k).le.tm) exit
            tmod(k+1)=tmod(k)
            k=k-1
         enddo
         tmod(k+1)=tm
      enddo
      do j=1,nm
         call hmodel(n,tmod(j),c,tt)
         rm(1:npkk)=c(1:npkk)
         em=e0+tmod(j)*(e1-e0)
         rm(1)=eprt(em,0)
         call addrec(rm,3)
         nmod=nmod+1
      enddo
   enddo

   !--the new grid replaces the old one
   call wrrec
   write(nsyso,'(/&
     &'' common grid: nodes computed .......... '',i10/&
     &''   candidates ......................... '',i10/&
     &''   candidates kept .................... '',i10/&
     &''   nodes of the model added ........... '',i10/&
     &''   nodes of the new grid .............. '',i10/&
     &''   intervals with a parabola .......... '',i10/&
     &''   parabola out of range, model kept .. '',i10)')&
     ne,ncnd,nck,nmod,nnew,npar,nrej
   deallocate(egt)
   deallocate(kgr)
   allocate(egt(nnew))
   allocate(kgr(nnew))
   egt(1:nnew)=eo(1:nnew)
   kgr(1:nnew)=ko(1:nnew)
   ngt=nnew
   ne=nnew
   isave=iold
   iold=inew
   inew=isave
   deallocate(r,f,fm,st,keep,lmid,buf,scr,eo,ko,rm)
   deallocate(lst,lpar,xcs,dsr,dst,kpr,kpt)
   if (allocated(rnew)) deallocate(rnew)
   return

   contains

      subroutine hmodel(n,t,c,tt)
      ! record and test quantities of the model at the fraction t of
      ! the interval between the computed nodes n and n+1
      integer::n,k
      real(kr)::t,c(*),tt(ntq),w
      w=t*(1-t)
      do k=1,npkk
         c(k)=r(k,n)+t*(r(k,n+1)-r(k,n))
      enddo
      ! parabola of three nodes where there is one (DLA, IAEA, 23 Dec 2026)
      if (lpar(n)) then
         do k=2,npkk
            c(k)=c(k)-kpr(k,n)*w
         enddo
         do k=1,ntq
            tt(k)=tqv(k,n)+t*(tqv(k,n+1)-tqv(k,n))-kpt(k,n)*w
         enddo
         return
      endif
      do k=2,nqc
         c(k)=c(k)-qmod(k,n+1)*w
      enddo
      do k=1,ntq
         tt(k)=tqv(k,n)+t*(tqv(k,n+1)-tqv(k,n))-qtq(k,n+1)*w
      enddo
      end subroutine hmodel

      logical function oktol(fa,sa,fb,sb,ft,stt,s)
      ! the straight line between the nodes a and b gives, at the
      ! fraction s, the values ft of the test point within the tolerance
      real(kr)::fa(nf),sa,fb(nf),sb,ft(nf),stt,s,al,v
      integer::j
      oktol=.false.
      do j=1,nf
         if (.not.lact(j)) cycle
         al=tolgr*max(abs(ft(j)),flr(j))
         if (j.eq.1.and.lact(2)) al=max(al,tolgr*abs(ft(2))/10)
         v=fa(j)+(fb(j)-fa(j))*s
         if (abs(v-ft(j)).gt.al) return
         if ((j.eq.1.or.j.ge.10).and.sa.gt.zero.and.sb.gt.zero) then
            v=(fa(j)/sa+(fb(j)/sb-fa(j)/sa)*s)*stt
            if (abs(v-ft(j)).gt.al) return
         endif
      enddo
      oktol=.true.
      end function oktol

      subroutine addrec(c,kk)
      ! next record of the new grid
      real(kr)::c(*)
      integer::kk
      real(kr),dimension(:,:),allocatable::tmp
      real(kr),dimension(:),allocatable::te
      integer,dimension(:),allocatable::tk
      if (.not.allocated(rnew)) allocate(rnew(npkk,nmx))
      if (nnew.ge.nmx) then
         nmx=2*nmx
         allocate(tmp(npkk,nmx))
         tmp(:,1:nnew)=rnew(:,1:nnew)
         call move_alloc(tmp,rnew)
         allocate(te(nmx))
         te(1:nnew)=eo(1:nnew)
         call move_alloc(te,eo)
         allocate(tk(nmx))
         tk(1:nnew)=ko(1:nnew)
         call move_alloc(tk,ko)
      endif
      nnew=nnew+1
      rnew(1:npkk,nnew)=c(1:npkk)
      eo(nnew)=c(1)
      ko(nnew)=kk
      end subroutine addrec

      subroutine wrrec
      ! write the records of the new grid
      integer::n,it
      do n=1,nnew
         it=n
         if (n.eq.nnew) it=-it
         call loada(it,rnew(1,n),npkk,inew,buf,nbuf)
      enddo
      end subroutine wrrec

   end subroutine hsel

   subroutine lod3(nt,mt,a3,found)
   !-------------------------------------------------------------------
   ! Load the TAB1 record of the section mt of File 3 of the tape nt
   ! (the evaluation) in a3, for terpa.  found is false if the section
   ! is not there.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides endf routines and variables
   ! externals
   integer::nt,mt
   real(kr),dimension(:),allocatable::a3
   logical::found
   ! internals
   integer::nb,nw,l,nwd
   real(kr),dimension(:),allocatable::tmp

   found=.false.
   if (allocated(a3)) deallocate(a3)
   allocate(tmp(npage+50))
   call findf(matd,3,0,nt)
   do
      call contio(nt,0,0,tmp,nb,nw)
      if (math.ne.matd.or.mfh.ne.3) exit
      if (mth.gt.mt) exit
      if (mth.eq.mt) then
         call tab1io(nt,0,0,tmp,nb,nw)
         nwd=6+2*n1h+2*n2h
         allocate(a3(nwd+npage+50))
         a3(1:nw)=tmp(1:nw)
         l=1
         do while (nb.ne.0)
            l=l+nw
            call moreio(nt,0,0,a3(l),nb,nw)
         enddo
         found=.true.
         exit
      endif
      call tosend(nt,0,0,tmp)
   enddo
   deallocate(tmp)
   return
   end subroutine lod3

   subroutine yzfix(a,a3,ylim,nfix,ymax)
   !-------------------------------------------------------------------
   ! Yield table a (TAB1) of a product of File 6 and cross section a3
   ! (TAB1) of its reaction: a yield above ylim at an energy where the
   ! cross section is zero is replaced by the yield of the nearest
   ! energy of the table where the cross section is not zero.  nfix
   ! yields were replaced; ymax keeps the largest one.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides terpa
   ! externals
   real(kr)::a(*),a3(*),ylim,ymax
   integer::nfix
   ! internals
   integer::nr,np,ib,i,j,jb,ip,ir,idis
   real(kr)::e,x,enx,db
   real(kr),dimension(:),allocatable::s
   logical,dimension(:),allocatable::bad
   logical::any
   real(kr),parameter::zero=0

   nfix=0
   nr=nint(a(5))
   np=nint(a(6))
   ib=6+2*nr
   any=.false.
   do i=1,np
      if (a(ib+2*i).gt.ylim) any=.true.
   enddo
   if (.not.any) return
   allocate(s(np))
   allocate(bad(np))
   do i=1,np
      e=a(ib+2*i-1)
      ip=2
      ir=1
      call terpa(x,e,enx,idis,a3,ip,ir)
      s(i)=x
      bad(i)=a(ib+2*i).gt.ylim.and.x.eq.zero
   enddo
   do i=1,np
      if (.not.bad(i)) cycle
      e=a(ib+2*i-1)
      jb=0
      db=0
      do j=1,np
         if (bad(j).or.s(j).le.zero) cycle
         if (jb.eq.0.or.abs(a(ib+2*j-1)-e).lt.db) then
            jb=j
            db=abs(a(ib+2*j-1)-e)
         endif
      enddo
      if (jb.gt.0) then
         if (a(ib+2*i).gt.ymax) ymax=a(ib+2*i)
         a(ib+2*i)=a(ib+2*jb)
         nfix=nfix+1
      endif
   enddo
   deallocate(s)
   deallocate(bad)
   return
   end subroutine yzfix

   subroutine addgt(e)
   !-------------------------------------------------------------------
   ! Store a node of the grid of the pendf tape as hinit reads it.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e
   ! internals
   real(kr),dimension(:),allocatable::tmp

   if (.not.allocated(egt)) allocate(egt(100000))
   if (ngt.ge.size(egt)) then
      allocate(tmp(2*size(egt)))
      tmp(1:ngt)=egt(1:ngt)
      call move_alloc(tmp,egt)
   endif
   ngt=ngt+1
   egt(ngt)=e
   return
   end subroutine addgt

   subroutine addce(e,mt)
   !-------------------------------------------------------------------
   ! Store an incident energy of a table of the evaluation as a
   ! candidate node: inside the grid of the tape and above the
   ! threshold of the reaction.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   integer::mt
   ! internals
   real(kr),dimension(:),allocatable::tmp
   ! same energy: below one unit of the ninth digit, which is 1e-9 to
   ! 1e-8 of the energy (see hgrid) (DLA, IAEA, 26 Dec 2026)
   real(kr),parameter::eps=5.e-10_kr

   real(kr)::x

   ! as the tape can hold it: nine digits between 0.1 eV and 10 MeV,
   ! seven outside
   x=eprt(e,0)
   if (x.le.elgr*(1+eps)) return
   if (x.ge.ehgr*(1-eps)) return
   if (mt.ge.1.and.mt.le.999) then
      if (x.le.thgr(mt)) return
   endif
   if (.not.allocated(ecn)) allocate(ecn(100000))
   if (ngc.ge.size(ecn)) then
      allocate(tmp(2*size(ecn)))
      tmp(1:ngc)=ecn(1:ngc)
      call move_alloc(tmp,ecn)
   endif
   ngc=ngc+1
   ecn(ngc)=x
   return
   end subroutine addce

   real(kr) function eshade(e)
   !-------------------------------------------------------------------
   ! Energy just below e as the tape can hold it (eprt of util: nine
   ! digits from 1 eV to 9.99 MeV, eight from 0.1 to 1 eV, seven
   ! outside).  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   ! internals

   ! the shared rule of util (DLA, IAEA, 26 Dec 2026)
   eshade=eprt(e,-1)
   return
   end function eshade

   real(kr) function eshadu(e)
   !-------------------------------------------------------------------
   ! Energy just above e as the tape can hold it (see eshade).
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   ! internals

   ! the shared rule of util (DLA, IAEA, 26 Dec 2026)
   eshadu=eprt(e,1)
   return
   end function eshadu

   logical function lowsid(e)
   !-------------------------------------------------------------------
   ! True when e is a node of the pendf tape and the lower side of a
   ! step that the evaluation gives with two energies a few units of
   ! the last digit apart instead of a repeated energy: the tape has a
   ! node within wstep above e and none within wstep below.  (With a
   ! repeated energy reconr leaves the lower side just below it and
   ! the upper side at it: false.)  (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e
   ! internals
   integer::lo,hi,mid,n
   ! same energy: below one unit of the ninth digit (see hgrid)
   ! (DLA, IAEA, 26 Dec 2026)
   real(kr),parameter::eps=5.e-10_kr

   lowsid=.false.
   if (ntp.lt.2) return
   if (e.lt.etp(1)*(1-eps).or.e.gt.etp(ntp)*(1+eps)) return
   ! last node not above e
   lo=1
   hi=ntp
   do while (hi-lo.gt.1)
      mid=(lo+hi)/2
      if (etp(mid).le.e*(1+eps)) then
         lo=mid
      else
         hi=mid
      endif
   enddo
   n=lo
   if (etp(hi).le.e*(1+eps)) n=hi
   if (abs(etp(n)-e).gt.eps*e) return
   if (n.ge.ntp) return
   if (etp(n+1).gt.etp(n)*(1+wstep)) return
   if (n.gt.1) then
      if (etp(n-1).ge.etp(n)*(1-wstep)) return
   endif
   lowsid=.true.
   return
   end function lowsid

   subroutine hzero(ntape)
   !-------------------------------------------------------------------
   ! Ranges of incident energy where the cross sections of File 3 of
   ! the pendf tape are zero (kzr = mt, zra to zrb): below the first
   ! point and above the last one of every section too.  The tape is
   ! at the head of mt1 on entry and on return.
   ! (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides endf routines and variables
   ! externals
   integer::ntape
   ! internals
   integer::nb,nw,l,i,mt
   real(kr),dimension(:),allocatable::a
   integer,parameter::nwa=20000

   nzr=0
   allocate(a(nwa))
   do
      call contio(ntape,0,0,a,nb,nw)
      if (math.ne.matd.or.mfh.ne.3) exit
      mt=mth
      call tab1io(ntape,0,0,a,nb,nw)
      l=6+2*nint(a(5))
      call zrbeg(mt)
      do
         do i=l+1,nw-1,2
            call zrpt(a(i),a(i+1))
         enddo
         if (nb.eq.0) exit
         call moreio(ntape,0,0,a,nb,nw)
         l=0
      enddo
      call zrend
      call tosend(ntape,0,0,a)
   enddo
   deallocate(a)
   call findf(matd,3,1,ntape)
   return
   end subroutine hzero

   subroutine zrbeg(k)
   !-------------------------------------------------------------------
   ! Start of the table with key k (see hzero).
   ! (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   integer::k

   kzr0=k
   lz1=.true.
   lzin=.false.
   return
   end subroutine zrbeg

   subroutine zrpt(x,y)
   !-------------------------------------------------------------------
   ! Next point of the table: a range of zeros goes from its first to
   ! its last point with zero.  (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::x,y
   real(kr),parameter::eps=5.e-10_kr
   real(kr),parameter::zero=0

   if (lz1) then
      ! zero below the first point
      lz1=.false.
      zr1=0
      if (y.eq.zero) then
         lzin=.true.
      else
         zr2=x*(1-3*eps)
         call zradd
      endif
   else if (y.eq.zero) then
      if (.not.lzin) zr1=x
      lzin=.true.
   else if (lzin) then
      call zradd
      lzin=.false.
   endif
   zr2=x
   return
   end subroutine zrpt

   subroutine zrend
   !-------------------------------------------------------------------
   ! End of the table: zero above the last point.
   ! (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   real(kr),parameter::eps=5.e-10_kr
   real(kr),parameter::big=1.e30_kr

   if (.not.lzin) zr1=zr2*(1+3*eps)
   zr2=big
   if (.not.lz1) call zradd
   return
   end subroutine zrend

   subroutine zradd
   !-------------------------------------------------------------------
   ! Store the range zr1 to zr2 of the table kzr0.
   ! (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   integer::n
   integer,dimension(:),allocatable::k
   real(kr),dimension(:),allocatable::t

   if (.not.allocated(kzr)) then
      allocate(kzr(2000))
      allocate(zra(2000))
      allocate(zrb(2000))
   endif
   if (nzr.ge.size(kzr)) then
      n=2*size(kzr)
      allocate(k(n))
      k(1:nzr)=kzr(1:nzr)
      call move_alloc(k,kzr)
      allocate(t(n))
      t(1:nzr)=zra(1:nzr)
      call move_alloc(t,zra)
      allocate(t(n))
      t(1:nzr)=zrb(1:nzr)
      call move_alloc(t,zrb)
   endif
   nzr=nzr+1
   kzr(nzr)=kzr0
   zra(nzr)=zr1
   zrb(nzr)=zr2
   return
   end subroutine zradd

   subroutine lzrng(k,x,lk,lz)
   !-------------------------------------------------------------------
   ! lk: there is a table with key k; lz: it is zero at x, as the tape
   ! can hold it.  (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides eprt
   integer::k
   real(kr)::x
   logical::lk,lz
   integer::i
   real(kr)::xx
   real(kr),parameter::eps=5.e-10_kr

   lk=.false.
   lz=.false.
   xx=eprt(x,0)
   do i=1,nzr
      if (kzr(i).ne.k) cycle
      lk=.true.
      if (xx.ge.zra(i)*(1-eps).and.xx.le.zrb(i)*(1+eps)) then
         lz=.true.
         return
      endif
   enddo
   return
   end subroutine lzrng

   logical function lzst(mf,mt,x)
   !-------------------------------------------------------------------
   ! True when a step at x of a table of file mf, reaction mt, changes
   ! nothing because the quantity that the table multiplies is zero
   ! there: the cross section of the pendf tape; for the spectra of
   ! File 15 the continuum photons of File 13 or 12.  A value of File
   ! 13 is itself a cross section, and a reaction that is not on the
   ! tape is not known: false.  (DLA, IAEA, 30 Dec 2026)
   !-------------------------------------------------------------------
   integer::mf,mt
   real(kr)::x
   logical::lk,lz

   lzst=.false.
   if (mt.lt.1.or.mt.gt.999.or.mf.eq.13) return
   if (mf.eq.15) then
      call lzrng(mt+1000,x,lk,lz)
      if (lk) then
         lzst=lz
      else
         call lzrng(mt+2000,x,lk,lz)
         lzst=lz
         if (.not.lz) call lzrng(mt,x,lk,lzst)
      endif
   else
      call lzrng(mt,x,lk,lzst)
   endif
   if (lzst) nzs=nzs+1
   return
   end function lzst

   subroutine adddk(e)
   !-------------------------------------------------------------------
   ! Store an energy on one side of a discontinuity of a table of the
   ! evaluation, as the tape can hold it: the selection of the nodes
   ! (hsel) never removes it.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   ! internals
   real(kr),dimension(:),allocatable::tmp

   if (.not.allocated(edk)) allocate(edk(2000))
   if (ndk.ge.size(edk)) then
      allocate(tmp(2*size(edk)))
      tmp(1:ndk)=edk(1:ndk)
      call move_alloc(tmp,edk)
   endif
   ndk=ndk+1
   edk(ndk)=eprt(e,0)
   return
   end subroutine adddk

   subroutine hsortr(x,n)
   !-------------------------------------------------------------------
   ! Sort x(1:n) in increasing order (heapsort).
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::x(*)
   ! internals
   integer::i,j,l,ir
   real(kr)::t

   if (n.lt.2) return
   l=n/2+1
   ir=n
   do
      if (l.gt.1) then
         l=l-1
         t=x(l)
      else
         t=x(ir)
         x(ir)=x(1)
         ir=ir-1
         if (ir.eq.1) then
            x(1)=t
            return
         endif
      endif
      i=l
      j=l+l
      do while (j.le.ir)
         if (j.lt.ir) then
            if (x(j).lt.x(j+1)) j=j+1
         endif
         if (t.lt.x(j)) then
            x(i)=x(j)
            i=j
            j=j+j
         else
            j=ir+1
         endif
      enddo
      x(i)=t
   enddo
   end subroutine hsortr

   subroutine hcand(ntape)
   !-------------------------------------------------------------------
   ! Candidate nodes of the common grid (tolgr>0).  To the nodes of
   ! the pendf tape (egt) are added
   !   - the incident energies of the tables of the evaluation that
   !     are not nodes of the tape: nubar (File 1), angular
   !     distributions (File 4), spectra (Files 5, 15), yields and
   !     distributions (File 6), photon multiplicities and production
   !     cross sections (Files 12, 13); both sides of a repeated
   !     energy (hstru),
   !   - the points that divide every interval wider than stgr in
   !     equal ratios not above stgr (7 digits).
   ! On return egt(1:ngt) is the merged grid and kgr(i) = 0 for a node
   ! of the tape, 1 for a point of the subdivision, 2 for an energy of
   ! the evaluation.  heatr computes at all of them.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides sigfig
   ! externals
   integer::ntape
   ! internals
   integer::i,j,n,k,nm,ns,ne2,nt
   real(kr)::a,b,x
   integer::nd,nin
   real(kr),dimension(:),allocatable::em
   integer,dimension(:),allocatable::km
   ! two energies are the same node when they differ by less than eps.
   ! It was 2e-9: with nine digits one unit of the last digit is 1e-9
   ! to 2e-9 of the energy wherever the energy starts with 5 to 9, so
   ! there the two sides of a step of a table (one unit apart) were
   ! taken as one node and the step became a ramp to the next node
   ! (FENDL-3.2d: 674 sides in 154 files, 656 of them at thresholds;
   ! File 4 junctions of Cr-50, Cr-53, Cr-54: steps of 22 to 52 % of
   ! the elastic heating).  5e-10 is below one unit of the ninth
   ! digit everywhere and far above the round-off of sigfig (1e-13)
   ! (DLA, IAEA, 26 Dec 2026)
   real(kr),parameter::eps=5.e-10_kr
   real(kr),parameter::e7=1.e-7_kr
   real(kr),parameter::small=1.e-9_kr
   real(kr),parameter::zero=0

   nt=ngt
   elgr=egt(1)
   ehgr=egt(ngt)
   ngc=0
   ndk=0
   nzs=0
   call hstru(ntape)
   ! damage: the elastic recoil reaches the displacement energy at
   ! e = ed (a+1)**2 / (4 a) (onset of the elastic damage) and the
   ! kick of the neutron in capture at e = ed (a+1) (a step of the
   ! capture damage when the photon kicks are added to it)
   if (break.gt.zero) then
      x=break*(awr+1)**2/(4*awr)
      call addce(x,0)
      ! only the two sides of the step: a node at the step itself is
      ! decided by round-off (the kick e/(a+1) against the
      ! displacement energy) and a calculation on the written tape
      ! could take the other side (FENDL-3.2d Hf-176, Hf-177: mt444
      ! 3.3 and 13.9 % at that node) (DLA, IAEA, 25 Dec 2026)
      x=break*(awr+1)
      call addce(eshade(x),0)
      call addce(eshadu(x),0)
   endif
   if (ngc.gt.1) call hsortr(ecn,ngc)

   !--merge the energies of the evaluation with the nodes of the tape
   allocate(em(ngt+ngc))
   allocate(km(ngt+ngc))
   nm=0
   j=1
   ne2=0
   nin=0
   do i=1,ngt
      do while (j.le.ngc)
         if (ecn(j).ge.egt(i)*(1-eps)) exit
         x=ecn(j)
         j=j+1
         ! no candidate inside an interval of the tape narrower than
         ! wstep: the two nodes of the tape are already the two sides
         ! of a step, and a node between them would get the half-way
         ! cross sections (C-12: tape 19 999 980 and 20 000 000 eV,
         ! candidate 19 999 990 eV, mt301 30-40 % below its two
         ! neighbours; Si-28) or would only repeat a side (histogram
         ! steps of File 12) (DLA, IAEA, 24 Dec 2026)
         if (i.gt.1) then
            if (egt(i).le.egt(i-1)*(1+wstep)) then
               nin=nin+1
               cycle
            endif
         endif
         if (nm.gt.0) then
            if (x.le.em(nm)*(1+eps)) cycle
         endif
         nm=nm+1
         em(nm)=x
         km(nm)=2
         ne2=ne2+1
      enddo
      do while (j.le.ngc)
         if (ecn(j).gt.egt(i)*(1+eps)) exit
         j=j+1
      enddo
      nm=nm+1
      em(nm)=egt(i)
      km(nm)=0
   enddo

   !--divide the wide intervals
   ns=0
   do i=1,nm-1
      a=em(i)
      b=em(i+1)
      if (a.gt.zero.and.b.gt.a*stgr)&
        ns=ns+ceiling(log(b/a)/log(stgr)-small)-1
   enddo
   deallocate(egt)
   allocate(egt(nm+ns+10))
   allocate(kgr(nm+ns+10))
   k=0
   ns=0
   do i=1,nm
      k=k+1
      egt(k)=em(i)
      kgr(k)=km(i)
      if (i.lt.nm) then
         a=em(i)
         b=em(i+1)
         if (a.gt.zero.and.b.gt.a*stgr) then
            n=ceiling(log(b/a)/log(stgr)-small)
            do j=1,n-1
               x=sigfig(a*(b/a)**(real(j,kr)/n),7,0)
               if (x.gt.egt(k)*(1+e7).and.x.lt.b*(1-e7)) then
                  k=k+1
                  egt(k)=x
                  kgr(k)=1
                  ns=ns+1
               endif
            enddo
         endif
      endif
   enddo
   ngt=k
   deallocate(em)
   deallocate(km)
   ! the two sides of the discontinuities of the tables: always kept
   nd=0
   if (ndk.gt.1) call hsortr(edk,ndk)
   j=1
   do i=1,ngt
      if (kgr(i).eq.0) cycle
      do while (j.le.ndk)
         if (edk(j).ge.egt(i)*(1-eps)) exit
         j=j+1
      enddo
      if (j.gt.ndk) exit
      if (edk(j).le.egt(i)*(1+eps)) then
         kgr(i)=4
         nd=nd+1
      endif
   enddo
   write(nsyso,'(/&
     &'' common grid: nodes of the tape ....... '',i10/&
     &''   energies of the evaluation added ... '',i10/&
     &''   (sides of discontinuities, kept) ... '',i10/&
     &''   points of the subdivision added .... '',i10)') nt,ne2,nd,ns
   if (nin.gt.0) write(nsyso,'(&
     &''   (inside a step of the tape, left out) '',i9)') nin
   if (nzs.gt.0) write(nsyso,'(&
     &''   (steps where the cross section is zero, side not added) '',i9)')&
     nzs
   return
   end subroutine hcand

   subroutine tab1x(ntape,a,mt,lx,c2,l1,l2,n2)
   !-------------------------------------------------------------------
   ! Read a tab1 record of the evaluation.  With lx its abscissas are
   ! incident energies: candidate nodes (both sides of a repeated
   ! one).  c2, l1, l2 and n2 of the record are returned.
   ! (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides tab1io,moreio
   ! externals
   integer::ntape,mt,l1,l2,n2
   logical::lx
   real(kr)::a(*),c2
   ! internals
   integer::nb,nw,l,i,nr,ip,j,law
   integer::nbt(20),inl(20)
   real(kr)::x,xl,yl
   logical::first
   integer::kz

   call tab1io(ntape,0,0,a,nb,nw)
   c2=a(2)
   l1=nint(a(3))
   l2=nint(a(4))
   nr=nint(a(5))
   n2=nint(a(6))
   l=6+2*nr
   first=.true.
   xl=0
   yl=0
   ip=0
   ! photons with a continuous spectrum (File 15): where they are not
   ! produced (DLA, IAEA, 30 Dec 2026)
   kz=0
   if (lx.and.mfh.eq.13.and.l2.eq.1) kz=mt+1000
   if (lx.and.mfh.eq.12.and.l2.eq.1) kz=mt+2000
   if (kz.gt.0) call zrbeg(kz)
   nbt=0
   inl=2
   do j=1,min(nr,20)
      nbt(j)=nint(a(5+2*j))
      inl(j)=nint(a(6+2*j))
   enddo
   do
      if (lx) then
         do i=l+1,nw-1,2
            x=a(i)
            ip=ip+1
            if (.not.first) then
               ! law of the interval that ends at this point
               law=2
               do j=1,min(nr,20)
                  if (nbt(j).ge.ip) then
                     law=inl(j)
                     exit
                  endif
               enddo
               ! (no side where the cross section is zero: lzst)
               ! (DLA, IAEA, 30 Dec 2026)
               if (x.eq.xl) then
                  if (.not.lzst(mfh,mt,x)) then
                     call addce(eshade(x),mt)
                     call adddk(eshade(x))
                     call adddk(x)
                  endif
               else if (law.eq.1.and.a(i+1).ne.yl) then
                  ! histogram: the value steps at this energy
                  if (.not.lzst(mfh,mt,x)) then
                     call addce(eshade(x),mt)
                     call adddk(eshade(x))
                     call adddk(x)
                  endif
               endif
            else if (a(i+1).ne.0) then
               ! the table starts with a value different from zero
               if (.not.lzst(mfh,mt,x)) then
                  call addce(eshade(x),mt)
                  call adddk(eshade(x))
                  call adddk(x)
               endif
            endif
            call addce(x,mt)
            if (kz.gt.0) call zrpt(x,a(i+1))
            xl=x
            yl=a(i+1)
            first=.false.
         enddo
      endif
      if (nb.eq.0) then
         ! the table ends with a value different from zero
         if (lx.and..not.first) then
            if (yl.ne.0) then
               if (.not.lzst(mfh,mt,xl)) then
                  call addce(eshadu(xl),mt)
                  call adddk(xl)
                  call adddk(eshadu(xl))
               endif
            endif
         endif
         if (kz.gt.0) call zrend
         exit
      endif
      call moreio(ntape,0,0,a,nb,nw)
      l=0
   enddo
   return
   end subroutine tab1x

   subroutine listx(ntape,a,c2,l1,l2,n2)
   !-------------------------------------------------------------------
   ! Read a list record of the evaluation; c2, l1, l2 and n2 of the
   ! record are returned.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides listio,moreio
   ! externals
   integer::ntape,l1,l2,n2
   real(kr)::a(*),c2
   ! internals
   integer::nb,nw

   call listio(ntape,0,0,a,nb,nw)
   c2=a(2)
   l1=nint(a(3))
   l2=nint(a(4))
   n2=nint(a(6))
   do while (nb.ne.0)
      call moreio(ntape,0,0,a,nb,nw)
   enddo
   return
   end subroutine listx

   subroutine hstru(ntape)
   !-------------------------------------------------------------------
   ! Incident energies of the tables of the evaluation (tape ntape),
   ! stored with addce:
   !   File 1  mt452, 455, 456 tabulated nubar
   !   File 4  energies of the Legendre sets and of the tables
   !   File 5  probabilities, energies of the spectra or of the
   !           parameters of the laws
   !   File 6  yields, energies of the distributions (laws 1, 2, 5, 7)
   !   File 12 multiplicities, File 13 photon production cross sections
   !   File 15 probabilities, energies of the spectra
   ! and the thresholds of the reactions from File 3 (thgr).  A
   ! repeated energy (a step, or the switch of representation of File
   ! 4) gives a node on each side.  (DLA, IAEA, 23 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides repoz,error
   ! externals
   integer::ntape
   ! internals
   integer::nb,nw,mf,mt,lvt,ltt,lnu,ldg,nk,ik,ne,ie,lf,law,lo
   integer::l1,l2,n2,nmu,imu,ipart
   integer::nr5,j5,lw5,nb5(20),il5(20)
   real(kr)::c2,e,el,qi
   real(kr),dimension(:),allocatable::a
   integer,parameter::nwa=200000
   real(kr),parameter::zero=0
   real(kr),parameter::small=1.e-9_kr

   allocate(a(nwa))
   thgr=0
   call repoz(ntape)
   call findf(matd,1,451,ntape)
   do
      call contio(ntape,0,0,a,nb,nw)
      if (math.ne.matd) exit
      if (mfh.eq.0) cycle
      mf=mfh
      mt=mth
      if (mf.eq.1.and.(mt.eq.452.or.mt.eq.455.or.mt.eq.456)) then
         ldg=l1h
         lnu=l2h
         if (mt.eq.455) then
            if (ldg.eq.0) then
               call listx(ntape,a,c2,l1,l2,n2)
            else
               call tab2io(ntape,0,0,a,nb,nw)
               ne=nint(a(6))
               do ie=1,ne
                  call listx(ntape,a,c2,l1,l2,n2)
                  call addce(c2,0)
               enddo
            endif
         endif
         if (lnu.eq.2) call tab1x(ntape,a,0,.true.,c2,l1,l2,n2)
      else if (mf.eq.3) then
         call tab1io(ntape,0,0,a,nb,nw)
         qi=a(2)
         if (mt.ge.1.and.mt.le.999.and.qi.lt.zero)&
           thgr(mt)=-qi*(awr+1)/awr*(1-small)
      else if (mf.eq.4) then
         lvt=l1h
         ltt=l2h
         if (lvt.eq.1) then
            call listx(ntape,a,c2,l1,l2,n2)
         else
            call contio(ntape,0,0,a,nb,nw)
         endif
         el=-1
         do ipart=1,2
            if (ipart.eq.1.and.ltt.ne.1.and.ltt.ne.3) cycle
            if (ipart.eq.2.and.ltt.ne.2.and.ltt.ne.3) cycle
            call tab2io(ntape,0,0,a,nb,nw)
            ne=nint(a(6))
            do ie=1,ne
               if (ipart.eq.1) then
                  call listx(ntape,a,e,l1,l2,n2)
               else
                  call tab1x(ntape,a,mt,.false.,e,l1,l2,n2)
               endif
               if (e.eq.el) then
                  if (.not.lzst(mf,mt,e)) call addce(eshade(e),mt)
               endif
               call addce(e,mt)
               el=e
            enddo
         enddo
      else if (mf.eq.5.or.mf.eq.15) then
         nk=n1h
         do ik=1,nk
            call tab1x(ntape,a,mt,.true.,c2,l1,lf,n2)
            if (lf.eq.1) then
               call tab2io(ntape,0,0,a,nb,nw)
               ne=nint(a(6))
               nr5=min(nint(a(5)),20)
               do j5=1,nr5
                  nb5(j5)=nint(a(5+2*j5))
                  il5(j5)=nint(a(6+2*j5))
               enddo
               el=-1
               do ie=1,ne
                  call tab1x(ntape,a,mt,.false.,e,l1,l2,n2)
                  if (e.eq.el) then
                     if (.not.lzst(mf,mt,e)) call addce(eshade(e),mt)
                  endif
                  ! histogram between incident energies: the spectrum
                  ! steps at the end of the interval (DLA, IAEA, 29 Dec 2026)
                  lw5=2
                  do j5=1,nr5
                     if (nb5(j5).ge.ie) then
                        lw5=il5(j5)
                        exit
                     endif
                  enddo
                  if (lw5.eq.1.and.ie.gt.1) then
                     if (.not.lzst(mf,mt,e)) then
                        call addce(eshade(e),mt)
                        call adddk(eshade(e))
                        call adddk(e)
                     endif
                  endif
                  call addce(e,mt)
                  el=e
               enddo
            else if (lf.eq.5) then
               call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
               call tab1x(ntape,a,mt,.false.,c2,l1,l2,n2)
            else if (lf.eq.7.or.lf.eq.9.or.lf.eq.12) then
               call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
            else if (lf.eq.11) then
               call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
               call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
            else
               call error('hstru','unknown law of File 5 or 15',' ')
            endif
         enddo
      else if (mf.eq.6) then
         nk=n1h
         do ik=1,nk
            call tab1x(ntape,a,mt,.true.,c2,l1,law,n2)
            if (law.eq.1.or.law.eq.2.or.law.eq.5) then
               call tab2io(ntape,0,0,a,nb,nw)
               ne=nint(a(6))
               el=-1
               do ie=1,ne
                  call listx(ntape,a,e,l1,l2,n2)
                  if (e.eq.el) then
                     if (.not.lzst(mf,mt,e)) call addce(eshade(e),mt)
                  endif
                  call addce(e,mt)
                  el=e
               enddo
            else if (law.eq.6) then
               call contio(ntape,0,0,a,nb,nw)
            else if (law.eq.7) then
               call tab2io(ntape,0,0,a,nb,nw)
               ne=nint(a(6))
               el=-1
               do ie=1,ne
                  call tab2io(ntape,0,0,a,nb,nw)
                  e=a(2)
                  nmu=nint(a(6))
                  if (e.eq.el) then
                     if (.not.lzst(mf,mt,e)) call addce(eshade(e),mt)
                  endif
                  call addce(e,mt)
                  el=e
                  do imu=1,nmu
                     call tab1x(ntape,a,mt,.false.,c2,l1,l2,n2)
                  enddo
               enddo
            endif
         enddo
      else if (mf.eq.12.or.mf.eq.13) then
         lo=l1h
         nk=n1h
         if (mf.eq.13.or.lo.eq.1) then
            if (nk.gt.1) call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
            do ik=1,nk
               call tab1x(ntape,a,mt,.true.,c2,l1,l2,n2)
            enddo
         endif
      endif
      call tosend(ntape,0,0,a)
   enddo
   deallocate(a)
   return
   end subroutine hstru

   subroutine hgrid(nsg,nou,itemp)
   !-------------------------------------------------------------------
   ! Copy the material written by hout on the scratch tape nsg to the
   ! output tape with all its MF3 sections on the common grid: the
   ! nodes that heatr added to the grid of the input tape (kgr>0) are
   ! added to every section inside its range, with the lin-lin value
   ! (the function is the same); the sections written by heatr have
   ! them already.  The thermal sections (mt221-250) and the sections
   ! that are not lin-lin are copied as they are.  The dictionary of
   ! File 1 is corrected.  (DLA, IAEA, 23 Dec 2026)
   ! The same for the sections of Files 10 and 13, which reconr writes
   ! on its union grid too (one table per final state in File 10; the
   ! total photon production in File 13): every table gets the nodes
   ! added inside its range.  (DLA, IAEA, 23 Dec 2026)
   ! The same for File 23, the fourth file that reconr writes on its
   ! union grid (one table per section, as File 3).  (DLA, IAEA,
   ! 25 Dec 2026)
   ! Gas production sections (mt203-207) found on the tape are from a
   ! gaspr run before heatr: at the nodes added they get the lin-lin
   ! value, not the gas production; a message asks for gaspr after
   ! heatr.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides repoz,error,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::nsg,nou,itemp
   ! internals
   integer::ngasf
   integer::nb,nw,i,j,na,n3,npo,ncs,mt,nx,inow,nwd,idict,ia,mfi,mti
   integer::ng,npa,ntb,k,nc1,mfs,n1013
   integer,parameter::n3max=1200
   integer::mt3(n3max),nc3(n3max),mf3s(n3max)
   real(kr),dimension(:),allocatable::a,ea
   integer,parameter::nwa=1000000

   !--nodes added to the grid of the tape
   allocate(ea(ngt+1))
   na=0
   do i=1,ngt
      if (kgr(i).gt.0) then
         na=na+1
         ea(na)=egt(i)
      endif
   enddo
   allocate(a(nwa))

   !--first pass: size of the sections of Files 3, 10 and 13
   call repoz(nsg)
   n3=0
   npa=0
   n1013=0
   ngasf=0
   do
      call contio(nsg,0,0,a,nb,nw)
      if (math.le.0) exit
      if (mfh.eq.0) cycle
      if (mfh.eq.3.or.mfh.eq.23) then
         mfs=mfh
         mt=mth
         ng=na
         if (mfs.eq.3) then
            if (mt.ge.221.and.mt.le.250) ng=0
            if (mt.ge.203.and.mt.le.207) ngasf=ngasf+1
            ! (an internal partial is not written by this run: a
            ! section of the input tape with its number goes on the
            ! common grid as the others; DLA, IAEA, 25 Dec 2026)
            do i=2,npk
               if (mtp(i).eq.mt.and..not.lhidp(mt)) ng=0
            enddo
         endif
         call regr3(nsg,0,1,ea,ng,npo,ncs)
         n3=n3+1
         if (n3.gt.n3max) call error('hgrid',&
           'too many sections in Files 3 and 23',' ')
         mt3(n3)=mt
         nc3(n3)=ncs
         mf3s(n3)=mfs
         if (mfs.eq.3.and.mt.eq.1) npa=npo
      else if (mfh.eq.10.or.mfh.eq.13) then
         ! tables of the section: ns final states (File 10); the
         ! total and, if there are several, the nk photons (File 13)
         mfs=mfh
         mt=mth
         ntb=n1h
         if (mfs.eq.13.and.ntb.gt.1) ntb=ntb+1
         ncs=1
         do k=1,ntb
            call regr3(nsg,0,-1,ea,na,npo,nc1)
            ncs=ncs+nc1-1
         enddo
         call tosend(nsg,0,0,a)
         n3=n3+1
         if (n3.gt.n3max) call error('hgrid',&
           'too many sections in Files 3, 10 and 13',' ')
         mt3(n3)=mt
         nc3(n3)=ncs
         mf3s(n3)=mfs
         n1013=n1013+1
      else
         call tosend(nsg,0,0,a)
      endif
   enddo

   ! gas sections of a gaspr run before heatr (DLA, IAEA, 25 Dec 2026)
   if (ngasf.gt.0.and.na.gt.0.and.itemp.eq.1) call mess('heatr',&
     'mt203-207 on the input tape: lin-lin at the nodes added',&
     'run gaspr after heatr to compute them on the common grid')

   !--second pass: dictionary
   call repoz(nsg)
   call contio(nsg,0,0,a,nb,nw)
   nx=n2h
   inow=7
   if (iverf.ge.5) then
      call contio(nsg,0,0,a(inow),nb,nw)
      inow=inow+6
      if (iverf.eq.6) then
         call contio(nsg,0,0,a(inow),nb,nw)
         inow=inow+6
      endif
   endif
   call hdatio(nsg,0,0,a(inow),nb,nw)
   nwd=nint(a(inow+4))
   if (iverf.ge.5) nx=nint(a(inow+5))
   inow=inow+nw
   do while (nb.ne.0)
      if (inow+npage+50.gt.nwa) call error('hgrid',&
        'storage exceeded',' ')
      call moreio(nsg,0,0,a(inow),nb,nw)
      inow=inow+nw
   enddo
   idict=inow
   if (idict+6*nx+50.gt.nwa) call error('hgrid',&
     'storage exceeded',' ')
   nw=nx
   call dictio(nsg,0,0,a(idict),nb,nw)
   do i=1,nx
      ia=idict+6*(i-1)
      mfi=nint(a(ia+2))
      mti=nint(a(ia+3))
      if (mfi.eq.3.or.mfi.eq.10.or.mfi.eq.13.or.mfi.eq.23) then
         do j=1,n3
            if (mf3s(j).eq.mfi.and.mt3(j).eq.mti) a(ia+4)=nc3(j)
         enddo
      endif
   enddo
   mfh=1
   mth=451
   inow=1
   call contio(0,nou,0,a(inow),nb,nw)
   inow=inow+6
   if (iverf.eq.6) then
      call contio(0,nou,0,a(inow),nb,nw)
      inow=inow+6
   endif
   if (iverf.gt.4) then
      call contio(0,nou,0,a(inow),nb,nw)
      inow=inow+6
   endif
   nw=6+nwd
   call hdatio(0,nou,0,a(inow),nb,nw)
   inow=inow+nw
   do while (nb.ne.0)
      call moreio(0,nou,0,a(inow),nb,nw)
      inow=inow+nw
   enddo
   nw=nx
   call dictio(0,nou,0,a(idict),nb,nw)
   call tofend(nsg,nou,0,a)

   !--second pass: the rest of the material
   do
      call contio(nsg,0,0,a,nb,nw)
      if (math.le.0) then
         call amend(nou,0)
         exit
      endif
      if (mfh.eq.0) then
         call afend(nou,0)
         cycle
      endif
      call contio(0,nou,0,a,nb,nw)
      if (mfh.eq.3.or.mfh.eq.23) then
         mt=mth
         ng=na
         if (mfh.eq.3) then
            if (mt.ge.221.and.mt.le.250) ng=0
            ! (an internal partial is not written by this run: a
            ! section of the input tape with its number goes on the
            ! common grid as the others; DLA, IAEA, 25 Dec 2026)
            do i=2,npk
               if (mtp(i).eq.mt.and..not.lhidp(mt)) ng=0
            enddo
         endif
         call regr3(nsg,nou,1,ea,ng,npo,ncs)
      else if (mfh.eq.10.or.mfh.eq.13) then
         mfs=mfh
         ntb=n1h
         if (mfs.eq.13.and.ntb.gt.1) ntb=ntb+1
         do k=1,ntb
            call regr3(nsg,nou,-1,ea,na,npo,nc1)
         enddo
         call tosend(nsg,nou,0,a)
      else
         call tosend(nsg,nou,0,a)
      endif
   enddo
   write(nsyso,'(/&
     &'' common grid: nodes added to the tape . '',i10/&
     &''   points of the total cross section .. '',i10/&
     &''   sections of files 10 and 13 ........ '',i10)') na,npa,n1013
   deallocate(a)
   deallocate(ea)
   return
   end subroutine hgrid

   subroutine fnadd(z,t,w)
   !-------------------------------------------------------------------
   ! Add one laboratory momentum node (pz along the
   ! incident direction, pt>=0 transverse modulus, weight w) to the
   ! fine-node buffer (fnz,fnt,fnw; nfn nodes).  Nodes with zero or
   ! negative weight are not added.
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::z,t,w
   ! internals
   integer::nn
   real(kr),dimension(:),allocatable::tmp
   real(kr),parameter::zero=0
   if (w.le.zero) return
   if (.not.allocated(fnz)) then
      allocate(fnz(100000))
      allocate(fnt(100000))
      allocate(fnw(100000))
   endif
   if (nfn.ge.size(fnz)) then
      nn=2*size(fnz)
      allocate(tmp(nn))
      tmp(1:nfn)=fnz(1:nfn)
      call move_alloc(tmp,fnz)
      allocate(tmp(nn))
      tmp(1:nfn)=fnt(1:nfn)
      call move_alloc(tmp,fnt)
      allocate(tmp(nn))
      tmp(1:nfn)=fnw(1:nfn)
      call move_alloc(tmp,fnw)
   endif
   nfn=nfn+1
   fnz(nfn)=z
   fnt(nfn)=t
   fnw(nfn)=w
   return
   end subroutine fnadd

   subroutine cvcmp(n,z,t,w,m,cz,ct,cw)
   !-------------------------------------------------------------------
   ! Compression of n momentum nodes of an axially
   ! symmetric distribution (pz, pt>=0, weight w>=0) on a cvnb x cvnb
   ! grid of (pz,pt) bins spanning the nodes.  Each bin is replaced by
   ! two nodes (cvemit)
   !    pz = <pz> -+ sigma(pz),  pt = sqrt(<pt**2>),  weight W/2
   ! so that the weight, <pz>, <pz**2> and <pt**2> of every bin are
   ! preserved.  The mean recoil energy of a sum of independent
   ! momenta depends only on these moments and is therefore kept
   ! exactly; the shape changes only within the bins.  The m output
   ! nodes (m <= cvmx) are normalized to unit weight; m=0 if the total
   ! weight is zero.
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::n,m
   real(kr)::z(*),t(*),w(*),cz(*),ct(*),cw(*)
   ! internals
   integer::i,iz,it,k
   real(kr)::zmin,zmax,tmax,dz,dt,ws
   real(kr)::bw(cvnb*cvnb),bz(cvnb*cvnb),bz2(cvnb*cvnb),bt2(cvnb*cvnb)
   real(kr),parameter::zero=0
   m=0
   if (n.le.0) return
   zmin=z(1)
   zmax=z(1)
   tmax=t(1)
   do i=2,n
      zmin=min(zmin,z(i))
      zmax=max(zmax,z(i))
      tmax=max(tmax,t(i))
   enddo
   dz=zmax-zmin
   dt=tmax
   bw=0
   bz=0
   bz2=0
   bt2=0
   do i=1,n
      if (w(i).le.zero) cycle
      iz=1
      if (dz.gt.zero) iz=min(int(max(z(i)-zmin,zero)/dz*cvnb),cvnb-1)+1
      it=1
      if (dt.gt.zero) it=min(int(max(t(i),zero)/dt*cvnb),cvnb-1)+1
      k=(iz-1)*cvnb+it
      bw(k)=bw(k)+w(i)
      bz(k)=bz(k)+w(i)*z(i)
      bz2(k)=bz2(k)+w(i)*z(i)*z(i)
      bt2(k)=bt2(k)+w(i)*t(i)*t(i)
   enddo
   ws=0
   do k=1,cvnb*cvnb
      ws=ws+bw(k)
   enddo
   if (ws.le.zero) return
   call cvemit(bw,bz,bz2,bt2,ws,m,cz,ct,cw)
   return
   end subroutine cvcmp

   subroutine cvemit(bw,bz,bz2,bt2,ws,m,cz,ct,cw,be,ce)
   !-------------------------------------------------------------------
   ! Nodes of the bins of cvcmp and cvdam: for each bin
   ! with weight W>0, <pz>-sigma and <pz>+sigma with W/2 each (one
   ! node with W if sigma=0) and pt=sqrt(<pt**2>); weights divided by
   ! the total ws.
   ! (DLA, IAEA, Oct 2026)
   ! be, ce (optional): weighted sum of the energy of the neutrons in
   ! every bin; its mean is given to the nodes of the bin
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::m
   real(kr)::bw(*),bz(*),bz2(*),bt2(*),ws,cz(*),ct(*),cw(*)
   real(kr),optional::be(*),ce(*)
   ! internals
   integer::k
   real(kr)::av,sg,tt
   real(kr),parameter::zero=0
   m=0
   do k=1,cvnb*cvnb
      if (bw(k).le.zero) cycle
      av=bz(k)/bw(k)
      sg=sqrt(max(bz2(k)/bw(k)-av*av,zero))
      tt=sqrt(max(bt2(k)/bw(k),zero))
      if (sg.gt.zero) then
         m=m+1
         cz(m)=av-sg
         ct(m)=tt
         cw(m)=bw(k)/(2*ws)
         if (present(be)) ce(m)=be(k)/bw(k)
         m=m+1
         cz(m)=av+sg
         ct(m)=tt
         cw(m)=bw(k)/(2*ws)
         if (present(be)) ce(m)=be(k)/bw(k)
      else
         m=m+1
         cz(m)=av
         ct(m)=tt
         cw(m)=bw(k)/ws
         if (present(be)) ce(m)=be(k)/bw(k)
      endif
   enddo
   return
   end subroutine cvemit

   subroutine cpksum(n,sz,st,sw,se,m,cz,ct,cw,p0,ar,d,erm)
   !-------------------------------------------------------------------
   ! Last momentum of cvdam for the neutrons of a reaction that also
   ! emits charged particles which the evaluation does not describe
   ! (lcpk).  The n nodes of the neutrons already added (sz, st, sw;
   ! se: their energy) and the m nodes of the last neutron (cz, ct,
   ! cw) are added with relative azimuth at the cvnphi midpoints and
   ! collected in bins of pz, pt and energy of the neutrons (cvnb x
   ! cvnb x cvne).  Every bin gives two nodes, pz = <pz> -+ sigma with
   ! pt = sqrt(<pt**2>) and its mean energy, at which the damage after
   ! the charged particles is evaluated (cpkdam): emitter of mass ar
   ! with er = |p0 z - sum p|**2/(2 ar) and the energy left
   ! p0**2/2 + q - energy of the neutrons - er.  The energy left
   ! decides what the charged particles take and is not fixed by the
   ! momentum of the sum: with the mean energy of bins of momentum
   ! alone the damage of Li-6 and Li-7 (n,2na), (n,3na) was 0.7 to
   ! 1.7 % above a Monte Carlo of the same emission.
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::n,m
   real(kr)::sz(*),st(*),sw(*),se(*),cz(*),ct(*),cw(*),p0,ar,d,erm
   ! internals
   integer,parameter::nb3=cvnb*cvnb*cvne
   integer::i,j,l,iz,it,ie,kb
   real(kr)::bw(nb3),bz(nb3),bz2(nb3),bt2(nb3),be(nb3),cs(cvnphi)
   real(kr)::zmin,zmax,tmax,emin,emax,dz,dt,de,x,y,a,b,ww,ej,ws
   real(kr)::av,sg,tt,em,er,eb,w2
   real(kr),parameter::zero=0
   real(kr),parameter::pi=3.14159265358979323846e0_kr
   d=0
   erm=0
   if (n.le.0.or.m.le.0.or.ar.le.zero) return
   do l=1,cvnphi
      cs(l)=cos((l-0.5e0_kr)*pi/cvnphi)
   enddo
   zmin=sz(1)
   zmax=sz(1)
   tmax=st(1)
   emin=se(1)
   emax=se(1)
   do i=2,n
      zmin=min(zmin,sz(i))
      zmax=max(zmax,sz(i))
      tmax=max(tmax,st(i))
      emin=min(emin,se(i))
      emax=max(emax,se(i))
   enddo
   a=cz(1)
   b=cz(1)
   y=ct(1)
   x=(cz(1)**2+ct(1)**2)/2
   ej=x
   do j=2,m
      a=min(a,cz(j))
      b=max(b,cz(j))
      y=max(y,ct(j))
      x=min(x,(cz(j)**2+ct(j)**2)/2)
      ej=max(ej,(cz(j)**2+ct(j)**2)/2)
   enddo
   zmin=zmin+a
   zmax=zmax+b
   tmax=tmax+y
   emin=emin+x
   emax=emax+ej
   dz=zmax-zmin
   dt=tmax
   de=emax-emin
   bw=0
   bz=0
   bz2=0
   bt2=0
   be=0
   do i=1,n
      do j=1,m
         ww=sw(i)*cw(j)/cvnphi
         x=sz(i)+cz(j)
         ej=se(i)+(cz(j)**2+ct(j)**2)/2
         iz=1
         if (dz.gt.zero) iz=min(int(max(x-zmin,zero)/dz*cvnb),cvnb-1)+1
         ie=1
         if (de.gt.zero) ie=min(int(max(ej-emin,zero)/de*cvne),cvne-1)+1
         a=st(i)**2+ct(j)**2
         b=2*st(i)*ct(j)
         do l=1,cvnphi
            y=sqrt(max(a+b*cs(l),zero))
            it=1
            if (dt.gt.zero) it=min(int(y/dt*cvnb),cvnb-1)+1
            kb=(((iz-1)*cvnb+it-1)*cvne)+ie
            bw(kb)=bw(kb)+ww
            bz(kb)=bz(kb)+ww*x
            bz2(kb)=bz2(kb)+ww*x*x
            bt2(kb)=bt2(kb)+ww*y*y
            be(kb)=be(kb)+ww*ej
         enddo
      enddo
   enddo
   ws=0
   do kb=1,nb3
      ws=ws+bw(kb)
   enddo
   if (ws.le.zero) return
   do kb=1,nb3
      if (bw(kb).le.zero) cycle
      av=bz(kb)/bw(kb)
      sg=sqrt(max(bz2(kb)/bw(kb)-av*av,zero))
      tt=max(bt2(kb)/bw(kb),zero)
      em=be(kb)/bw(kb)
      w2=bw(kb)/(2*ws)
      do l=1,2
         x=p0-av-sg
         if (l.eq.2) x=p0-av+sg
         er=(x*x+tt)/(2*ar)
         eb=p0*p0/2+qcpk-em-er
         d=d+w2*cpkdam(er,eb)
         erm=erm+w2*er
      enddo
   enddo
   return
   end subroutine cpksum

   subroutine cvdam(nset,ns,io,cz,ct,cw,p0,zr,ar,zl,al,d,erm)
   !-------------------------------------------------------------------
   ! Mean damage energy of the residual nucleus after the
   ! independent emission of nset particles, each with an axially
   ! symmetric laboratory momentum distribution given by compressed
   ! nodes (set k: ns(k) nodes from position io(k)+1 of cz, ct, cw,
   ! unit total weight; the same set may be given several times for
   ! identical particles):
   !    er = |p0 z - sum_k p_k|**2/(2 ar),  d = <df(er;zr,ar,zl,al)>,
   !    erm = <er>,
   ! p0=sqrt(2 e), momenta in units sqrt(neutron mass * eV).
   ! The momenta are added one at a time.  For the sum S of the first
   ! k-1 momenta and p_k with relative azimuth phi,
   !    pz = Sz + pkz,  pt = sqrt(St**2 + pkt**2 + 2 St pkt cos(phi)),
   ! phi at the cvnphi midpoints of (0,pi) (equal weights; the
   ! integrand is periodic and even in phi, so the rule is exact for
   ! cos(n phi) up to n = 2 cvnphi-1).  For k < nset the sum is
   ! compressed again with the bins of cvcmp (moments kept); the last
   ! momentum is integrated directly.  nset=1 gives the exact
   ! one-particle value of the nodes.
   ! (DLA, IAEA, Oct 2026)
   ! lcpk (the particles are the neutrons of a reaction that also
   ! emits charged particles which the evaluation does not describe;
   ! zr, ar: the nucleus left by the neutrons): at every node the
   ! damage after the emission of the charged particles, cpkdam(er,u),
   ! u = p0**2/2 + q - energy of the neutrons - er.  For several
   ! neutrons the momentum of their sum does not fix their energy: the
   ! compressed sums carry the mean energy of their bins and the last
   ! momentum is added in bins of momentum and energy (cpksum).
   ! (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::nset,ns(*),io(*)
   real(kr)::cz(*),ct(*),cw(*),p0,zr,ar,zl,al,d,erm
   ! internals
   integer::i,j,l,k,n,m,iz,it,kb
   real(kr)::sz(cvmx),st(cvmx),sw(cvmx),cs(cvnphi)
   real(kr)::bw(cvnb*cvnb),bz(cvnb*cvnb),bz2(cvnb*cvnb),bt2(cvnb*cvnb)
   real(kr)::zmin,zmax,tmax,dz,dt,x,y,a,b,ww,er,dum,ws,eb
   integer::kend
   real(kr)::se(cvmx),be(cvnb*cvnb),ej
   real(kr),parameter::zero=0
   real(kr),parameter::pi=3.14159265358979323846e0_kr
   d=0
   erm=0
   if (nset.le.0.or.ar.le.zero) return
   dum=df(zero,zr,ar,zl,al)
   if (nset.eq.1) then
      do i=io(1)+1,io(1)+ns(1)
         er=((p0-cz(i))**2+ct(i)**2)/(2*ar)
         ! continuum mt91 whose residual breaks up (flag LR): the
         ! fragments share e+qm-ep-er, ep energy of the neutron of
         ! the node (DLA, IAEA, 18 Dec 2026)
         if (lbkc) then
            eb=p0*p0/2+qmbk-(cz(i)**2+ct(i)**2)/2-er
            d=d+cw(i)*brkdam(er,eb,zl,al)
         else if (lcpk) then
            ! charged particles emitted after the neutron of the node
            ! (DLA, IAEA, 24 Dec 2026)
            eb=p0*p0/2+qcpk-(cz(i)**2+ct(i)**2)/2-er
            d=d+cw(i)*cpkdam(er,eb)
         else
            d=d+cw(i)*df(er,zr,ar,zl,al)
         endif
         erm=erm+cw(i)*er
      enddo
      return
   endif
   do l=1,cvnphi
      cs(l)=cos((l-0.5e0_kr)*pi/cvnphi)
   enddo
   n=ns(1)
   do i=1,n
      sz(i)=cz(io(1)+i)
      st(i)=ct(io(1)+i)
      sw(i)=cw(io(1)+i)
      se(i)=(sz(i)**2+st(i)**2)/2
   enddo
   ! lcpk: the sums carry the energy of their neutrons (DLA, IAEA, 24 Dec 2026)
   kend=nset-1
   ej=0
   do k=2,kend
      zmin=sz(1)
      zmax=sz(1)
      tmax=st(1)
      do i=2,n
         zmin=min(zmin,sz(i))
         zmax=max(zmax,sz(i))
         tmax=max(tmax,st(i))
      enddo
      a=cz(io(k)+1)
      b=cz(io(k)+1)
      y=ct(io(k)+1)
      do j=io(k)+2,io(k)+ns(k)
         a=min(a,cz(j))
         b=max(b,cz(j))
         y=max(y,ct(j))
      enddo
      zmin=zmin+a
      zmax=zmax+b
      tmax=tmax+y
      dz=zmax-zmin
      dt=tmax
      bw=0
      bz=0
      bz2=0
      bt2=0
      be=0
      do i=1,n
         do j=io(k)+1,io(k)+ns(k)
            if (lcpk) ej=se(i)+(cz(j)**2+ct(j)**2)/2
            ww=sw(i)*cw(j)/cvnphi
            x=sz(i)+cz(j)
            iz=1
            if (dz.gt.zero) iz=min(int(max(x-zmin,zero)/dz*cvnb),cvnb-1)+1
            a=st(i)**2+ct(j)**2
            b=2*st(i)*ct(j)
            do l=1,cvnphi
               y=sqrt(max(a+b*cs(l),zero))
               it=1
               if (dt.gt.zero) it=min(int(y/dt*cvnb),cvnb-1)+1
               kb=(iz-1)*cvnb+it
               bw(kb)=bw(kb)+ww
               bz(kb)=bz(kb)+ww*x
               bz2(kb)=bz2(kb)+ww*x*x
               bt2(kb)=bt2(kb)+ww*y*y
               if (lcpk) be(kb)=be(kb)+ww*ej
            enddo
         enddo
      enddo
      ws=0
      do kb=1,cvnb*cvnb
         ws=ws+bw(kb)
      enddo
      if (ws.le.zero) return
      if (lcpk) then
         call cvemit(bw,bz,bz2,bt2,ws,m,sz,st,sw,be,se)
      else
         call cvemit(bw,bz,bz2,bt2,ws,m,sz,st,sw)
      endif
      n=m
   enddo
   ! charged particles emitted after the neutrons: last momentum in
   ! bins of momentum and energy (DLA, IAEA, 24 Dec 2026)
   if (lcpk) then
      k=nset
      call cpksum(n,sz,st,sw,se,ns(k),cz(io(k)+1),ct(io(k)+1),&
        cw(io(k)+1),p0,ar,d,erm)
      return
   endif
   k=nset
   do i=1,n
      do j=io(k)+1,io(k)+ns(k)
         x=p0-sz(i)-cz(j)
         a=x*x+st(i)**2+ct(j)**2
         b=2*st(i)*ct(j)
         ww=sw(i)*cw(j)/cvnphi
         do l=1,cvnphi
            er=(a+b*cs(l))/(2*ar)
            if (er.lt.zero) er=0
            d=d+ww*df(er,zr,ar,zl,al)
            erm=erm+ww*er
         enddo
      enddo
   enddo
   return
   end subroutine cvdam

   subroutine dirnod(e,ep,awr,wt)
   !-------------------------------------------------------------------
   ! Laboratory momentum nodes of one neutron emitted with
   ! laboratory energy ep (File 5 energies are laboratory energies) at
   ! incident energy e, with the File 4 angular distribution stored by
   ! anitab, added to the fine-node buffer with total weight wt.
   !   no File 4 (n4e=0): isotropic in the laboratory (as tdfn).
   !   LCT=1: pz=v mu, pt=v sqrt(1-mu**2) at the nodes mu4 (weights
   !      w4), v=sqrt(2 ep).
   !   LCT=2: cm cosines mu_c at fixed laboratory speed v (as anipz),
   !      V=sqrt(2e)/(awr+1): for v >= V, u=-V mu_c+sqrt(v**2-V**2
   !      (1-mu_c**2)), pz=V+u mu_c, pt=u sqrt(1-mu_c**2), weights w4;
   !      for v < V, the two branches u=-V mu_c -+ sqrt(...) on
   !      mu_c < -sqrt(1-v**2/V**2) (64-point rule), renormalized.
   ! Between the incident energies of File 4 the node sets of the two
   ! tables are mixed with the weight of the File 4 law in e (law 1:
   ! lower table; laws 2 and 4: linear in e; laws 3 and 5: linear in
   ! ln e), i.e. the distribution is interpolated (anipz interpolated
   ! <pz> with the law).  Below the first energy the distribution is
   ! isotropic in the frame of the data, as in anipz.  Negative values
   ! of a Legendre distribution are set to zero (the weights of each
   ! table are renormalized to unit area).
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e,ep,awr,wt
   ! internals
   integer::k,nk,ik,lw,kk(2),iq
   real(kr)::wk(2),v,vl,t
   real(kr),parameter::zero=0
   real(kr),parameter::small=1.e-10_kr
   if (wt.le.zero) return
   vl=sqrt(2*max(ep,zero))
   if (vl.le.zero) then
      call fnadd(zero,zero,wt)
      return
   endif
   v=sqrt(2*e)/(awr+1)
   if (n4e.le.0) then
      call isolab
      return
   endif
   nk=1
   wk(1)=1
   if (iso4.eq.1) then
      kk(1)=1
   else if (e.lt.e4(1)*(1-small)) then
      if (lct4.ne.2) then
         call isolab
         return
      endif
      kk(1)=0
   else if (e.ge.e4(n4e)) then
      kk(1)=n4e
   else
      kk(1)=n4e
      do k=1,n4e-1
         if (e.ge.e4(k).and.e.lt.e4(k+1)) then
            lw=law4(k)
            t=(e-e4(k))/(e4(k+1)-e4(k))
            if ((lw.eq.3.or.lw.eq.5).and.e4(k).gt.zero)&
              t=log(e/e4(k))/log(e4(k+1)/e4(k))
            if (lw.eq.1) t=0
            kk(1)=k
            wk(1)=1-t
            if (t.gt.zero) then
               nk=2
               kk(2)=k+1
               wk(2)=t
            endif
            exit
         endif
      enddo
   endif
   do ik=1,nk
      if (wk(ik).gt.zero) call add1(kk(ik),wt*wk(ik))
   enddo
   return
   contains
      subroutine isolab
      ! isotropic in the laboratory (64-point rule) (DLA, IAEA)
      real(kr)::mu
      do iq=1,64
         mu=g64x(iq)
         call fnadd(vl*mu,vl*sqrt(max(1-mu*mu,zero)),wt*g64w(iq)/2)
      enddo
      end subroutine isolab
      subroutine add1(kq,wa)
      ! nodes of the table kq (0: isotropic cm) with total weight wa (DLA, IAEA)
      integer::kq,is
      real(kr)::wa,mu,u,r,ms,a,b,w,g,sp
      if (lct4.eq.1) then
         sp=0
         do iq=k4o(kq),k4o(kq)+k4n(kq)-1
            if (w4(iq).gt.zero) sp=sp+w4(iq)
         enddo
         if (sp.le.zero) return
         do iq=k4o(kq),k4o(kq)+k4n(kq)-1
            mu=mu4(iq)
            call fnadd(vl*mu,vl*sqrt(max(1-mu*mu,zero)),wa*w4(iq)/sp)
         enddo
      else if (vl.ge.v) then
         if (kq.eq.0) then
            do iq=1,64
               mu=g64x(iq)
               u=-v*mu+sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
               call fnadd(v+u*mu,u*sqrt(max(1-mu*mu,zero)),wa*g64w(iq)/2)
            enddo
         else
            sp=0
            do iq=k4o(kq),k4o(kq)+k4n(kq)-1
               if (w4(iq).gt.zero) sp=sp+w4(iq)
            enddo
            if (sp.le.zero) return
            do iq=k4o(kq),k4o(kq)+k4n(kq)-1
               mu=mu4(iq)
               u=-v*mu+sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
               call fnadd(v+u*mu,u*sqrt(max(1-mu*mu,zero)),wa*w4(iq)/sp)
            enddo
         endif
      else
         ! v < V: backward cone, two branches, renormalized
         ms=-sqrt(1-(vl/v)**2)
         a=(ms-1)/2
         b=(ms+1)/2
         sp=0
         do iq=1,64
            mu=b*g64x(iq)+a
            g=max(gcm4(kq,mu),zero)
            sp=sp+2*b*g64w(iq)*g
         enddo
         if (sp.le.zero) return
         do iq=1,64
            mu=b*g64x(iq)+a
            w=b*g64w(iq)*max(gcm4(kq,mu),zero)/sp
            r=sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
            do is=1,2
               u=-v*mu+r
               if (is.eq.2) u=-v*mu-r
               call fnadd(v+u*mu,abs(u)*sqrt(max(1-mu*mu,zero)),wa*w)
            enddo
         enddo
      endif
      end subroutine add1
   end subroutine dirnod

   real(kr) function gcm4(kk,mu)
   !-------------------------------------------------------------------
   ! Normalized File 4 distribution stored by anitab at energy index kk
   ! (0: isotropic), at the cosine mu (moved out of anipz,
   ! where it was the internal function gcm, to be used by dirnod).
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   use mathm ! provides legndr
   use endf  ! provides terp1
   ! externals
   integer::kk
   real(kr)::mu
   ! internals
   integer::il,j,lw,jo
   real(kr)::p(66),x1,x2,y1,y2,y
   real(kr),parameter::zero=0
   gcm4=0.5_kr
   if (kk.eq.0) return
   if (kind4(kk).eq.0) return
   if (kind4(kk).eq.1) then
      call legndr(mu,p,max(r4n(kk),1))
      gcm4=0.5_kr
      do il=1,r4n(kk)
         gcm4=gcm4+(2*il+1)*rp4(r4o(kk)+il-1)*p(il+1)/2
      enddo
   else
      gcm4=0
      jo=r4o(kk)
      do j=2,r4n(kk)
         x1=rp4(jo+2*(j-2))
         y1=rp4(jo+2*(j-2)+1)
         x2=rp4(jo+2*(j-1))
         y2=rp4(jo+2*(j-1)+1)
         if (mu.ge.x1.and.mu.le.x2.and.x2.gt.x1) then
            lw=lp4((jo+2*(j-1)+1)/2)
            if ((lw.eq.4.or.lw.eq.5).and.(y1.le.zero.or.y2.le.zero)) lw=2
            if ((lw.eq.3.or.lw.eq.5).and.x1.le.zero) lw=2
            call terp1(x1,y1,x2,y2,mu,y,lw)
            gcm4=y
            exit
         endif
      enddo
   endif
   if (s4(kk).gt.zero) gcm4=gcm4/s4(kk)
   return
   end function gcm4

   subroutine anitab(nin,matd,mtd)
   !-------------------------------------------------------------------
   ! Read the File 4 angular distribution of reaction mtd (neutron-
   ! only reaction given with Files 4 and 5) and store, for each
   ! incident energy, a quadrature of the normalized distribution
   ! in mu (nodes mu4, weights w4 = quadrature weight * f(mu)) and
   ! its mean cosine f14, in the frame of the data (lct4).
   !   LTT=1 (Legendre): 64-point Gauss rule on (-1,1); the
   !         distribution f(mu)=1/2+sum (2l+1)/2 a_l P_l(mu) is
   !         used as given (no truncation of negative values), so that
   !         f14 = a_1 exactly.
   !   LTT=2 (tabulated): 4-point Gauss rule in each panel of the
   !         table, f(mu) from the panel interpolation law (exact
   !         moments for histogram and linear panels).
   !   LTT=3: both representations, Legendre below and tables above
   !         the transition energy.
   !   LTT=0 or LI=1: isotropic; nothing is stored for LCT=1 (no
   !         correction); for LCT=2 one isotropic set is stored.
   ! The incident-energy interpolation law of the TAB2 records is kept
   ! (law4).  Below the first incident energy the distribution is
   ! isotropic in the frame of the data (as in hgtfle).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   use endf ! provides findf,contio,listio,tab1io,tab2io,moreio,terp1
   use util ! provides error
   use mathm ! provides legndr
   ! externals
   integer::nin,matd,mtd
   ! internals
   integer::i,found,nb,nw,lvt,ltt,li,nseg,iseg,kind,ne,ie,l,nl,nr1,np1
   integer::ib,iq,j,lw,il,nr2,kk,ii,krp
   integer,parameter::nbmax=400000,nemax=5000,nkmax=500000,nrmx=50
   integer::nbt2(nrmx),int2(nrmx)
   real(kr),dimension(:),allocatable::b
   real(kr)::p(66),en,x1,x2,y1,y2,xm,ym,s,pdf
   real(kr),dimension(4),parameter::q4x=(/&
      -.861136312e0_kr,-.339981044e0_kr,.339981044e0_kr,.861136312e0_kr/)
   real(kr),dimension(4),parameter::q4w=(/&
      .347854845e0_kr,.652145155e0_kr,.652145155e0_kr,.347854845e0_kr/)
   real(kr),parameter::zero=0

   n4e=0
   iso4=0
   lct4=1
   found=0
   do i=1,n4mt
      if (mt4l(i).eq.mtd) found=1
   enddo
   if (found.eq.0) return
   if (.not.allocated(e4)) then
      allocate(e4(nemax),f14(nemax),law4(nemax),k4o(nemax),k4n(nemax))
      allocate(mu4(nkmax),w4(nkmax))
      allocate(s4(nemax),kind4(nemax),r4o(nemax),r4n(nemax))
      allocate(rp4(nkmax),lp4(nkmax))
   endif
   allocate(b(nbmax))
   call findf(matd,4,mtd,nin)
   call contio(nin,0,0,b,nb,nw)
   lvt=nint(b(3))
   ltt=nint(b(4))
   if (lvt.eq.0) then
      call contio(nin,0,0,b,nb,nw)
   else
      call listio(nin,0,0,b,nb,nw)
      l=1
      do while (nb.ne.0)
         l=l+nw
         call moreio(nin,0,0,b(l),nb,nw)
      enddo
   endif
   li=nint(b(3))
   lct4=nint(b(4))
   if (lct4.ne.1) lct4=2
   kk=0
   krp=0
   ! isotropic distribution
   if (ltt.eq.0.or.li.eq.1) then
      if (lct4.eq.2) then
         iso4=1
         n4e=1
         e4(1)=0
         law4(1)=2
         k4o(1)=1
         k4n(1)=64
         kind4(1)=0
         s4(1)=1
         do iq=1,64
            mu4(iq)=g64x(iq)
            w4(iq)=g64w(iq)/2
         enddo
         f14(1)=0
      endif
      deallocate(b)
      return
   endif
   nseg=1
   if (ltt.eq.3) nseg=2
   do iseg=1,nseg
      kind=ltt
      if (ltt.eq.3) kind=iseg
      call tab2io(nin,0,0,b,nb,nw)
      nr2=nint(b(5))
      ne=nint(b(6))
      if (nr2.gt.nrmx) call error('anitab','too many interpolation ranges',' ')
      do j=1,nr2
         nbt2(j)=nint(b(5+2*j))
         int2(j)=nint(b(6+2*j))
      enddo
      do ie=1,ne
         l=1
         if (kind.eq.1) then
            call listio(nin,0,0,b(l),nb,nw)
         else
            call tab1io(nin,0,0,b(l),nb,nw)
         endif
         do while (nb.ne.0)
            l=l+nw
            if (l.gt.nbmax-1000) call error('anitab','storage exceeded',' ')
            call moreio(nin,0,0,b(l),nb,nw)
         enddo
         en=b(2)
         n4e=n4e+1
         if (n4e.gt.nemax) call error('anitab','too many energies',' ')
         e4(n4e)=en
         ! interpolation law from this energy to the next one
         lw=int2(nr2)
         do j=nr2,1,-1
            if (ie+1.le.nbt2(j)) lw=int2(j)
         enddo
         law4(n4e)=lw
         k4o(n4e)=kk+1
         if (kind.eq.1) then
            ! Legendre coefficients a_1..a_nl in b(7..6+nl)
            nl=min(nint(b(5)),64)
            kind4(n4e)=1
            r4o(n4e)=krp+1
            r4n(n4e)=nl
            do il=1,nl
               krp=krp+1
               if (krp.gt.nkmax) call error('anitab','too many coefficients',' ')
               rp4(krp)=b(6+il)
            enddo
            do iq=1,64
               call legndr(g64x(iq),p,max(nl,1))
               pdf=0.5_kr
               do il=1,nl
                  pdf=pdf+(2*il+1)*b(6+il)*p(il+1)/2
               enddo
               kk=kk+1
               if (kk.gt.nkmax) call error('anitab','too many nodes',' ')
               mu4(kk)=g64x(iq)
               w4(kk)=g64w(iq)*pdf
            enddo
         else
            ! tabulated f(mu): panels with their interpolation law
            nr1=nint(b(5))
            np1=nint(b(6))
            ib=7+2*nr1
            kind4(n4e)=2
            r4o(n4e)=krp+1
            r4n(n4e)=np1
            ii=1
            do j=1,np1
               do while (j.gt.nint(b(5+2*ii)).and.ii.lt.nr1)
                  ii=ii+1
               enddo
               krp=krp+2
               if (krp.gt.nkmax) call error('anitab','too many points',' ')
               rp4(krp-1)=b(ib+2*(j-1))
               rp4(krp)=b(ib+2*(j-1)+1)
               ! law of the panel (j-1,j) stored at point j
               lp4(krp/2)=nint(b(6+2*ii))
            enddo
            ii=1
            do j=1,np1-1
               do while (j+1.gt.nint(b(5+2*ii)).and.ii.lt.nr1)
                  ii=ii+1
               enddo
               lw=nint(b(6+2*ii))
               x1=b(ib+2*(j-1))
               y1=b(ib+2*(j-1)+1)
               x2=b(ib+2*j)
               y2=b(ib+2*j+1)
               if (x2.le.x1) cycle
               if ((lw.eq.4.or.lw.eq.5).and.(y1.le.zero.or.y2.le.zero)) lw=2
               if ((lw.eq.3.or.lw.eq.5).and.x1.le.zero) lw=2
               do iq=1,4
                  xm=(x1+x2)/2+(x2-x1)/2*q4x(iq)
                  call terp1(x1,y1,x2,y2,xm,ym,lw)
                  kk=kk+1
                  if (kk.gt.nkmax) call error('anitab','too many nodes',' ')
                  mu4(kk)=xm
                  w4(kk)=q4w(iq)*(x2-x1)/2*ym
               enddo
            enddo
         endif
         k4n(n4e)=kk-k4o(n4e)+1
         ! normalize and mean cosine
         s=0
         do iq=k4o(n4e),kk
            s=s+w4(iq)
         enddo
         s4(n4e)=s
         f14(n4e)=0
         if (s.gt.zero) then
            do iq=k4o(n4e),kk
               w4(iq)=w4(iq)/s
               f14(n4e)=f14(n4e)+w4(iq)*mu4(iq)
            enddo
         endif
      enddo
   enddo
   deallocate(b)
   return
   end subroutine anitab

   real(kr) function anipz(e,ep,awr)
   !-------------------------------------------------------------------
   ! Mean laboratory momentum along the incident direction of one
   ! neutron emitted with laboratory energy ep (File 5 energies are
   ! always laboratory energies) and the File 4 angular distribution
   ! stored by anitab, for incident energy e (neutron mass units).
   !   LCT=1: pz = sqrt(2 ep) <mu>.
   !   LCT=2: the File 4 distribution g(mu_c) is in the centre of mass.
   !   At fixed laboratory speed v=sqrt(2 ep) the laboratory cosine
   !   mu_L and the CM cosine are related by the velocity addition
   !   v n_L = V z + u n_c (V=sqrt(2e)/(awr+1)):
   !      u = sqrt(v**2+V**2-2 v V mu_L), mu_c = (v mu_L - V)/u,
   !   and the laboratory distribution is g_L(mu_L) = g(mu_c) J,
   !   J = d mu_c/d mu_L = v**2 (v - V mu_L)/u**3 (Jacobian at fixed
   !   laboratory energy).  <pz> = v int mu_L g_L d mu_L / int g_L.
   !   v >= V: mu_c covers (-1,1) once and the integral is done in the
   !      variable mu_c (same result, no singularity at v=V):
   !      <pz> = int g(mu_c) (V + u mu_c) d mu_c,
   !      u = -V mu_c + sqrt(v**2 - V**2 (1-mu_c**2)).
   !   v < V: only mu_c < -sqrt(1-v**2/V**2) is reachable, twice (two
   !      laboratory directions); g_L is renormalized to unit area:
   !      <pz> = sum(+,-) int g (V + u(+,-) mu_c) d mu_c /
   !             (2 int g d mu_c), on (-1, -sqrt(1-v**2/V**2)).
   ! The result is interpolated between incident energies with the
   ! File 4 law (moments are linear in the distribution).
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   use endf ! provides terp1
   use mathm ! provides legndr
   ! externals
   real(kr)::e,ep,awr
   ! internals
   integer::k,lw
   real(kr)::v,vl,p1,p2
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   anipz=0
   if (n4e.le.0) return
   vl=sqrt(2*max(ep,zero))
   v=sqrt(2*e)/(awr+1)
   if (iso4.eq.1) then
      anipz=pzk(1)
      return
   endif
   if (e.lt.e4(1)*(1-small)) then
      if (lct4.eq.2) anipz=pzk(0)
      return
   endif
   if (e.ge.e4(n4e)) then
      anipz=pzk(n4e)
      return
   endif
   do k=1,n4e-1
      if (e.ge.e4(k).and.e.lt.e4(k+1)) then
         p1=pzk(k)
         p2=pzk(k+1)
         lw=law4(k)
         if ((lw.eq.4.or.lw.eq.5).and.p1*p2.le.zero) lw=lw-2
         call terp1(e4(k),p1,e4(k+1),p2,e,anipz,lw)
         return
      endif
   enddo
   anipz=pzk(n4e)
   return
   contains
      real(kr) function pzk(kk)
      ! kk=0: isotropic CM distribution (below the first energy)
      integer::kk,iq,is
      real(kr)::u,mu,r,ms,a,b,w,g,sn,sg
      if (lct4.eq.1) then
         pzk=vl*f14(kk)
         return
      endif
      pzk=0
      if (vl.ge.v) then
         if (kk.eq.0) then
            do iq=1,64
               mu=g64x(iq)
               u=-v*mu+sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
               pzk=pzk+g64w(iq)/2*(v+u*mu)
            enddo
         else
            do iq=k4o(kk),k4o(kk)+k4n(kk)-1
               mu=mu4(iq)
               u=-v*mu+sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
               pzk=pzk+w4(iq)*(v+u*mu)
            enddo
         endif
      else
         ! v < V: backward cone, two branches, renormalized
         if (vl.le.zero) return
         ms=-sqrt(1-(vl/v)**2)
         a=(ms-1)/2
         b=(ms+1)/2
         sn=0
         sg=0
         do iq=1,64
            mu=b*g64x(iq)+a
            w=b*g64w(iq)
            g=gcm4(kk,mu)
            r=sqrt(max(vl*vl-v*v*(1-mu*mu),zero))
            do is=1,2
               u=-v*mu+r
               if (is.eq.2) u=-v*mu-r
               sn=sn+w*g*(v+u*mu)
               sg=sg+w*g
            enddo
         enddo
         if (sg.gt.zero) pzk=sn/sg
      endif
      end function pzk
   end function anipz

   subroutine ubtab6(a,b,w,intf,lang,u1,u2,k)
   !-------------------------------------------------------------------
   ! File 6 LAW=1: bring the tables a (lower incident energy) and b
   ! (upper) to an incident energy between them, weight w of b.
   ! Unit base in E' for every law but 1 (2-5 as 22-25; 11-15 too:
   ! corresponding points do not keep the normalization of the
   ! tables): the continuum points of each table are moved to the
   ! interpolated range [E'min, E'max] and their values divided by
   ! the scale; k=2, the caller weights the two results with 1-w and
   ! w.  Law 1: the lower table, k=1.  The discrete lines are not
   ! moved.  Where the lower table is a degenerate threshold table
   ! (range below ubdeg times the range of the upper one) the two
   ! tables are returned as they are, k=2.  (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   integer::intf,lang,k
   real(kr)::a(*),b(*),w
   real(kr),dimension(:),allocatable::u1,u2
   integer::nwa,nwb,nda,ndb,npa,npb,nca,ncb,i,j,ia,ib,m
   real(kr)::a0,a1,b0,b1,x0,x1,sc
   real(kr),parameter::zero=0
   nwa=6+nint(a(5))
   nwb=6+nint(b(5))
   m=max(nwa,nwb)
   if (allocated(u1)) then
      if (size(u1).lt.m) deallocate(u1)
   endif
   if (.not.allocated(u1)) allocate(u1(m))
   if (allocated(u2)) then
      if (size(u2).lt.m) deallocate(u2)
   endif
   if (.not.allocated(u2)) allocate(u2(m))
   u1(1:nwa)=a(1:nwa)
   u2(1:nwb)=b(1:nwb)
   k=2
   nda=nint(a(3))
   ndb=nint(b(3))
   npa=nint(a(6))
   npb=nint(b(6))
   if (npa.le.0.or.npb.le.0) return
   nca=nint(a(5))/npa
   ncb=nint(b(5))/npb
   if (intf.eq.1) then
      k=1
      return
   endif
   if (npa-nda.ge.2.and.npb-ndb.ge.2) then
      if (a(7+nca*(npa-1))-a(7+nca*nda).lt.ubdeg*&
        (b(7+ncb*(npb-1))-b(7+ncb*ndb))) return
   endif
   if (npa-nda.lt.2.or.npb-ndb.lt.2) return
   ia=7+nca*nda
   ib=7+ncb*ndb
   a0=a(ia)
   a1=a(7+nca*(npa-1))
   b0=b(ib)
   b1=b(7+ncb*(npb-1))
   if (a1.le.a0.or.b1.le.b0) return
   if ((a1-a0).lt.ubdeg*(b1-b0)) return
   x0=a0+w*(b0-a0)
   x1=a1+w*(b1-a1)
   if (x1.le.x0) return
   sc=(x1-x0)/(a1-a0)
   do i=nda+1,npa
      j=7+nca*(i-1)
      u1(j)=x0+(a(j)-a0)*sc
      u1(j+1)=a(j+1)/sc
      if (lang.eq.1) u1(j+2:j+nca-1)=a(j+2:j+nca-1)/sc
   enddo
   sc=(x1-x0)/(b1-b0)
   do i=ndb+1,npb
      j=7+ncb*(i-1)
      u2(j)=x0+(b(j)-b0)*sc
      u2(j+1)=b(j+1)/sc
      if (lang.eq.1) u2(j+2:j+ncb-1)=b(j+2:j+ncb-1)/sc
   enddo
   return
   end subroutine ubtab6

   integer function nw7tab(a)
   !-------------------------------------------------------------------
   ! Number of words of a File 6 LAW=7 table (TAB2 and its TAB1s).
   ! (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::a(*)
   integer::l,imu
   l=7+2*nint(a(5))
   do imu=1,nint(a(6))
      l=l+6+2*nint(a(l+4))+2*nint(a(l+5))
   enddo
   nw7tab=l-1
   return
   end function nw7tab

   subroutine ubtab7(a,b,w,intf,u1,u2,k)
   !-------------------------------------------------------------------
   ! File 6 LAW=7: bring the tables a (lower incident energy) and b
   ! (upper) to an incident energy between them, weight w of b, as
   ! ubtab6 does for LAW=1.  Unit base in E' with the range of the
   ! whole table, [smallest first E', largest last E'] of its
   ! cosines: all the cosine tables of a table are moved with the
   ! same scale; k=2 (laws 11-15 too).  Law 1: the lower table, k=1.
   ! Degenerate threshold table: the two tables as they are, k=2.
   ! (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   integer::intf,k
   real(kr)::a(*),b(*),w
   real(kr),dimension(:),allocatable::u1,u2
   integer::nwa,nwb,m,l,imu,nr,np,i,ib
   real(kr)::a0,a1,b0,b1,x0,x1,sc
   nwa=nw7tab(a)
   nwb=nw7tab(b)
   m=max(nwa,nwb)
   if (allocated(u1)) then
      if (size(u1).lt.m) deallocate(u1)
   endif
   if (.not.allocated(u1)) allocate(u1(m))
   if (allocated(u2)) then
      if (size(u2).lt.m) deallocate(u2)
   endif
   if (.not.allocated(u2)) allocate(u2(m))
   u1(1:nwa)=a(1:nwa)
   u2(1:nwb)=b(1:nwb)
   k=2
   if (intf.eq.1) then
      k=1
      return
   endif
   !--range of each table, and same structure?
   a0=huge(a0)
   a1=-huge(a1)
   l=7+2*nint(a(5))
   do imu=1,nint(a(6))
      nr=nint(a(l+4))
      np=nint(a(l+5))
      ib=l+5+2*nr
      if (np.gt.0) then
         a0=min(a0,a(ib+1))
         a1=max(a1,a(ib+2*np-1))
      endif
      l=l+6+2*nr+2*np
   enddo
   b0=huge(b0)
   b1=-huge(b1)
   l=7+2*nint(b(5))
   do imu=1,nint(b(6))
      nr=nint(b(l+4))
      np=nint(b(l+5))
      ib=l+5+2*nr
      if (np.gt.0) then
         b0=min(b0,b(ib+1))
         b1=max(b1,b(ib+2*np-1))
      endif
      l=l+6+2*nr+2*np
   enddo
   if (a1.gt.a0.and.b1.gt.b0.and.(a1-a0).lt.ubdeg*(b1-b0)) return
   if (a1.le.a0.or.b1.le.b0) return
   if ((a1-a0).lt.ubdeg*(b1-b0)) return
   x0=a0+w*(b0-a0)
   x1=a1+w*(b1-a1)
   if (x1.le.x0) return
   sc=(x1-x0)/(a1-a0)
   l=7+2*nint(a(5))
   do imu=1,nint(a(6))
      nr=nint(a(l+4))
      np=nint(a(l+5))
      ib=l+5+2*nr
      do i=1,np
         u1(ib+2*i-1)=x0+(a(ib+2*i-1)-a0)*sc
         u1(ib+2*i)=a(ib+2*i)/sc
      enddo
      l=l+6+2*nr+2*np
   enddo
   sc=(x1-x0)/(b1-b0)
   l=7+2*nint(b(5))
   do imu=1,nint(b(6))
      nr=nint(b(l+4))
      np=nint(b(l+5))
      ib=l+5+2*nr
      do i=1,np
         u2(ib+2*i-1)=x0+(b(ib+2*i-1)-b0)*sc
         u2(ib+2*i)=b(ib+2*i)/sc
      enddo
      l=l+6+2*nr+2*np
   enddo
   return
   end subroutine ubtab7

   subroutine ubtab5(a,x0,x1,u)
   !-------------------------------------------------------------------
   ! File 5 tabulated spectrum a (TAB1 record) moved to the range
   ! [x0,x1] of E' (unit base); result u.  (DLA, IAEA, 19 Dec 2026)
   !-------------------------------------------------------------------
   real(kr)::a(*),x0,x1
   real(kr),dimension(:),allocatable::u
   integer::nr,np,ib,i,m
   real(kr)::a0,a1,sc
   nr=nint(a(5))
   np=nint(a(6))
   ib=6+2*nr
   m=ib+2*np
   if (allocated(u)) then
      if (size(u).lt.m) deallocate(u)
   endif
   if (.not.allocated(u)) allocate(u(m))
   u(1:m)=a(1:m)
   if (np.lt.2) return
   a0=a(ib+1)
   a1=a(ib+2*np-1)
   if (a1.le.a0.or.x1.le.x0) return
   sc=(x1-x0)/(a1-a0)
   do i=1,np
      u(ib+2*i-1)=x0+(a(ib+2*i-1)-a0)*sc
      u(ib+2*i)=a(ib+2*i)/sc
   enddo
   return
   end subroutine ubtab5

   subroutine sixbar(e,ebar,yld,dame,nin,c,ncmax,nscr,b,nbmax,&
     n2,j6,irec,jrec,iflag)
   !-------------------------------------------------------------------
   ! Calculate charged-particle ebar and damage energy
   ! for reactions represented using ENDF-6 File 6.
   ! If recoil subsection is not given, attempt to compute
   ! from the distribution for the heavy emitted particle.
   ! For normal particles, irec is zero.  For recoil cases,
   ! irec is the index of the section for the driving particle.
   !-------------------------------------------------------------------
   use util ! provides skiprz,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,n2,j6,irec,jrec,ncmax,nbmax,nscr,iflag
   real(kr)::e,ebar,yld,dame
   real(kr)::c(ncmax),b(nbmax)
   ! internals
   integer::matd,mfd,mtd,l,nb,nw,ik,nnt,nmu,imu,mf1,mt1,idis
   integer::ip,ir,idisc,iraw,nne,ne,law,lang,lep,intl
   real(kr)::disc102,zp,zt,ap,at,ztt,pe,eihi,f,d,s,enext
   real(kr)::elo,ehi,flo,fhi,dlo,dhi
   real(kr)::yph,en102
   ! two-body reactions (law 2) at every incident energy
   ! (DLA, IAEA, 18 Dec 2026)
   integer::nw6
   real(kr)::w6,s2,d2
   real(kr),dimension(:),allocatable,save::c6lo
   real(kr),dimension(:),allocatable,save::c6u1,c6u2
   integer,save::int6f
   ! nodes of the current table interval (DLA, IAEA, 19 Dec 2026)
   integer,parameter::nnu6mx=129
   integer,parameter::ndir6=2
   integer,parameter::npas6=6
   real(kr),parameter::tol6=5.e-4_kr
   real(kr),parameter::flr6=1.e-6_kr
   integer,save::nnu6=0,nru6=0
   logical,save::oku6(nnu6mx)
   real(kr),save::enu6(nnu6mx),snu6(nnu6mx),dnu6(nnu6mx)
   character(60)::strng
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::zero=0
   save iraw,nne,ne,law,lang,lep,intl
   save elo,ehi,flo,fhi,dlo,dhi
   save disc102,zp,ap,zt,at
   ! done6 is false while tables of the current subsection
   ! remain unread (energy grid of the pendf tape ends below the last
   ! incident energy of the subsection) (DLA, IAEA, 6 Oct 2026)
   logical,save::done6=.true.
   ! flo, dlo and fhi, dhi computed (DLA, IAEA, 23 Dec 2026)
   logical,save::llv6=.true.,lhv6=.true.
   ! tables that do not cover the range of the reaction: yield used
   ! outside its table (lyx6), first table compressed to the threshold
   ! below it (lsx6, from esx6; cfx6 the first table, cex6 its copy
   ! with zero secondary energies) (DLA, IAEA, 23 Dec 2026)
   logical,save::lyx6=.false.,lys6=.false.,lsx6=.false.
   logical,save::lms6(3)=.false.
   integer::ly1,lyn,nwx,lx,imx,nrx,npx,ncx,ix
   real(kr),save::esx6=0
   real(kr),dimension(:),allocatable,save::cex6,cfx6
   real(kr),parameter::scx6=1.e-9_kr
   real(kr),parameter::tlx6=1.e-5_kr

   !--initialize for this subsection when e=0.
   if (e.gt.zero) go to 300
   if (irec.eq.0) then
      if (.not.done6.and.j6.gt.1) then
         ! the previous subsection was not read to its
         ! end; position the tape at the start of subsection j6 (the
         ! LANL code read the next subsection from the wrong place:
         ! zap=0, law=0 and a fortran read error, e.g. JENDL-5 N-14)
         ! (DLA, IAEA, Oct 2026)
         call findf(math,6,mth,nin)
         l=1
         call contio(nin,0,0,c(l),nb,nw)
         do ik=1,j6-1
            call tab1io(nin,0,0,c(l),nb,nw)
            do while (nb.ne.0)
               call moreio(nin,0,0,c(l),nb,nw)
            enddo
            law=l2h
            call skip6(nin,0,0,c(l),law)
         enddo
      endif
      done6=.true.
      go to 110
   endif
   done6=.true.
   if (jrec.gt.0) irec=jrec

   !--for recoils, back up to the driving particle,
   !--or restore position after doing recoil.
  100 continue
   matd=math
   mfd=6
   mtd=mth
   call skiprz(nin,-2)
   call findf(matd,mfd,mtd,nin)
   l=1
   call contio(nin,0,0,c(l),nb,nw)
   ik=0
   do while (ik.lt.irec-1)
      ik=ik+1
      call tab1io(nin,0,0,c(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         call moreio(nin,0,0,c(l),nb,nw)
         l=l+nw
      enddo
      law=l2h
      call skip6(nin,0,0,c(l),law)
   enddo
   if (jrec.eq.irec) then
      irec=0
      jrec=0
   endif

   !--start reading in the desired subsection
  110 continue
   l=1
   call tab1io(nin,0,0,c(l),nb,nw)
   l=l+nw
   do while (nb.ne.0)
      call moreio(nin,0,0,c(l),nb,nw)
      l=l+nw
   enddo
   zap=c1h
   awp=c2h
   law=l2h
   ! a product of an exclusive reaction (not mt5, not fission) exists
   ! over the whole range of the reaction (DLA, IAEA, 23 Dec 2026)
   lyx6=mth.ne.5.and.mth.ne.38.and.(mth.lt.18.or.mth.gt.21)
   lys6=.false.
   lsx6=.false.
   lms6=.false.
   if (lyx6.and.irec.eq.0) then
      ly1=7+2*nint(c(5))
      lyn=ly1+2*nint(c(6))-2
      if (e0mk.gt.zero.and.c(ly1+1).ne.zero.and.&
        c(ly1).gt.e0mk*(1+tlx6).and.c(lyn).ge.c(ly1)) lys6=.true.
   endif

   !--error for awp=0. for non photons
   if (zap.ne.0.and.awp.eq.0) then
     write(strng,'(''awp is zero for for mt'',i3,'' particle '',i5)')&
       mth,nint(zap)
     call error('sixbar',strng,' ')
   endif

   iflag=0
   disc102=0
   if (zap.eq.zero) then
      iflag=1
      disc102=awp
      awp=0
   endif
   ebar=0
   yld=0

   !--File 6 capture recoil rejected by the kinematic check
   !--in hinit; the photon-momentum recoil (mt6no) is used instead
   ! (DLA, IAEA, 5 Oct 2026)
   if (mth.eq.102.and.irec.eq.0.and.zap.gt.zero.and.i6g.gt.0) then
      if (mt6bad(i6g).eq.j6) then
         call skip6(nin,0,0,c(l),law)
         ebar=-2
         return
      endif
   endif
   if (law.gt.0) go to 150

   !--warning for law=0.
   write(strng,'(''no distribution for mt'',i3,'' particle '',i5)')&
     mth,nint(zap)
   call mess('sixbar',strng,' ')
   ebar=-2
   return

   !--watch for 2-body recoils
  150 continue
   if (law.ne.4) go to 210
   irec=j6-1
   jrec=j6+1
   go to 100

   !--continue processing this subsection
  210 continue
   zp=int(zap/1000)
   zt=int(zat/1000)
   if (irec.gt.0) zp=zt-zp
   ap=awp
   if (irec.gt.0) ap=awr+1-awp
   at=awr
   if (zap.eq.zero) then
       ap=awr+1
       zp=zt
   endif
   dame=df(e,zp,ap,zt,at)
   ! two-body recoil (given with law 4 or generated) of a reaction
   ! whose residual breaks up (flag LR of File 3), e.g. the Be-8 of
   ! B-10(n,t0), LR=29 or 22: damage of the fragments (getsix), as
   ! disbar does for the levels of File 4; they share QM-QI.  The
   ! code took the damage of the unbroken residual (same in the LANL
   ! code).  The mean recoil energy (heating) is not changed.
   ! (DLA, IAEA, 19 Dec 2026)
   lbk6=.false.
   if (idame.gt.0.and.irec.gt.0.and.mth.ne.102.and.&
     (law.eq.2.or.law.eq.3)) then
      call brkset(lrbk,mth,zp,ap)
      lbk6=nbk.gt.0
      ebk6=qmbk-qibk
      if (ebk6.lt.zero) ebk6=0
   endif
   if (disc102.gt.zero) go to 295
   if (law.ne.3.and.law.ne.6) then
      call tab2io(nin,0,0,c(l),nb,nw)
      lang=nint(c(l+2))
      lep=nint(c(l+3))
      ne=n2h
      nnt=l+6
      intl=nint(c(nnt+1))
      int6f=intl
      intl=2
      l=l+nw
   endif
   nne=0
   iraw=l
   jmk6=j6
   if (irec.gt.0) jmk6=irec
   if (law.eq.3) go to 230
   if (law.eq.6) go to 240
   if (law.eq.7) go to 250

   !--laws 1, 2, and 5.
   call listio(nin,0,0,c(l),nb,nw)
   l=l+nw
   do while (nb.ne.0)
      call moreio(nin,0,0,c(l),nb,nw)
      l=l+nw
   enddo
   nne=nne+1
   call mrkenr(jmk6,c(iraw+1))
   elo=c(iraw+1)
   ehi=0
   dhi=0
   fhi=0
   go to 290

   !--law 3 -- isotropic distribution
  230 continue
   ehi=emax
   lang=0
   return

   !--law 6 -- phase-space distribution
  240 continue
   call contio(nin,0,0,c(l),nb,nw)
   lang=0
   lep=2
   l=l+nw
   ehi=emax
   dhi=0
   fhi=0
   return

   !--law 7 -- laboratory angle-energy law
  250 continue
   call tab2io(nin,0,0,c(l),nb,nw)
   nmu=n2h
   l=l+nw
   do imu=1,nmu
      call tab1io(nin,0,0,c(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         call moreio(nin,0,0,c(l),nb,nw)
         l=l+nw
      enddo
   enddo
   nne=nne+1
   call mrkenr(jmk6,c(iraw+1))
   elo=c(iraw+1)
   ehi=0
   dhi=0
   fhi=0

   !--compute low values of ebar and dame
  290 continue
   done6=(nne.ge.ne)
   ! the yield table starts above the threshold and so does the first
   ! spectrum table (laws 1 and 7, no discrete lines): keep it and a
   ! copy with zero secondary energies, the threshold table that the
   ! evaluation does not give (DLA, IAEA, 23 Dec 2026)
   if (lys6.and.irec.eq.0.and.mth.ne.102.and.(law.eq.1.or.law.eq.7)) then
      if (elo.gt.e0mk*(1+tlx6)) then
         if (law.eq.1) then
            nwx=6+nint(c(iraw+4))
         else
            nwx=nw7tab(c(iraw))
         endif
         if (allocated(cex6)) deallocate(cex6)
         if (allocated(cfx6)) deallocate(cfx6)
         allocate(cex6(nwx))
         allocate(cfx6(nwx))
         cfx6(1:nwx)=c(iraw:iraw+nwx-1)
         cex6(1:nwx)=c(iraw:iraw+nwx-1)
         lsx6=.true.
         if (law.eq.1) then
            npx=nint(cex6(6))
            if (nint(cex6(3)).gt.0.or.npx.lt.2) then
               lsx6=.false.
            else
               ncx=nint(cex6(5))/npx
               do ix=1,npx
                  lx=7+ncx*(ix-1)
                  cex6(lx)=cex6(lx)*scx6
                  cex6(lx+1)=cex6(lx+1)/scx6
                  if (lang.eq.1.and.ncx.gt.2)&
                    cex6(lx+2:lx+ncx-1)=cex6(lx+2:lx+ncx-1)/scx6
               enddo
            endif
         else
            lx=7+2*nint(cex6(5))
            do imx=1,nint(cex6(6))
               nrx=nint(cex6(lx+4))
               npx=nint(cex6(lx+5))
               do ix=1,npx
                  cex6(lx+6+2*nrx+2*(ix-1))=cex6(lx+6+2*nrx+2*(ix-1))*scx6
                  cex6(lx+7+2*nrx+2*(ix-1))=cex6(lx+7+2*nrx+2*(ix-1))/scx6
               enddo
               lx=lx+6+2*nrx+2*npx
            enddo
         endif
         esx6=e0mk
      endif
   endif
   if (mth.ne.102.or.irec.eq.0) then
      call getsix(elo,flo,dlo,c(iraw),law,lang,lep,irec)
   else
      ztt=int(zat/1000)
      call tabsq6(flo,dlo,c(iraw),law,lep,ztt,awrt,elo,c(1))
   endif
   llv6=.true.
   lhv6=.true.
   ! subsection with only one incident energy (NE=1); the
   ! LANL code read the next record as a second table.  The single
   ! table is used at all incident energies. (DLA, IAEA, Oct 2026)
   if (ne.eq.1) then
      write(strng,'(''mt'',i3,'' particle '',i6,'' has NE=1'')')&
        mth,nint(zap)
      call mess('sixbar',strng,'the only table is used at all energies')
      ehi=emax
      fhi=flo
      dhi=dlo
   endif
   if ((mth.ge.18.and.mth.le.21).or.mth.eq.38) then
      matd=math
      mf1=1
      mt1=452
      if (nply.gt.0) mt1=456
      ! delayed neutrons are treated the same as fast neutrons.
      ! this will cause a slight overestimate of en for fission.
      ! ... but when nply.ne.0, use prompt neutron data only.
      call hgtyld(e,enext,idis,yld,matd,mf1,mt1,nscr,b,nbmax)
   endif
   return

  295 continue
   yld=1
   call skip6(nin,0,0,c(l),law)
   return

   !--normal entry
  300 continue
   !--discrete relativistic capture gamma (mf6/mt102)
   !--treatment for H-1 in ENDF/B-VII.0, ENDF/B-VII.1 and ENDF/B-VIII.0
   ! (DLA, IAEA)
   if (disc102.gt.zero) go to 430

   !--interpolate for particle yield
   ip=2
   ir=1
   call terpa(pe,e,eihi,idisc,c(1),ip,ir)
   ! yield table that starts above or ends below the energy, with a
   ! yield different from zero there: that yield is used (the code
   ! took zero, as the LANL code; e.g. the alphas of FENDL-3.2d Be-9
   ! mt16, table from 2.01 MeV, threshold 1.7488 MeV)
   ! (DLA, IAEA, 23 Dec 2026)
   if (lyx6.and.irec.eq.0.and.xsnow.gt.zero) then
      ly1=7+2*nint(c(5))
      lyn=ly1+2*nint(c(6))-2
      ! only tables with increasing energies
      if (c(lyn).lt.c(ly1)) then
         continue
      else if (e.lt.c(ly1)*(1-tlx6).and.c(ly1+1).ne.zero) then
         pe=c(ly1+1)
         if (.not.lms6(1)) call yxmes(1,c(ly1),lys6)
         lms6(1)=.true.
      else if (e.gt.c(lyn)*(1+tlx6).and.c(lyn+1).ne.zero) then
         pe=c(lyn+1)
         if (.not.lms6(2)) call yxmes(2,c(lyn),.false.)
         lms6(2)=.true.
      endif
   endif

   !--recoil treatment
   if (irec.gt.0) pe=1

   !--is desired energy in current panel
  305 continue
   if (e.lt.ehi*(1-small)) go to 400
   if (nne.eq.1) go to 310
   if (nne.eq.ne.and.e.le.ehi*(1+small)) go to 400
   if (nne.eq.ne) go to 450

   !--no. slide high-energy data into low-energy positions
   !--and read in new high energy data.
   elo=ehi
   flo=fhi
   dlo=dhi
   llv6=lhv6

   !--read in new data for high energy
   !--laws 1, 2, and 5.
  310 continue
   nnu6=0
   nru6=0
   if (law.eq.1.or.law.eq.2.or.law.eq.5) then
      ! law 2: keep the angular table that becomes the lower one
      ! (DLA, IAEA, 18 Dec 2026)
      if (law.eq.2.or.law.eq.1) then
         nw6=6+nint(c(iraw+4))
         if (allocated(c6lo)) then
            if (size(c6lo).lt.nw6) deallocate(c6lo)
         endif
         if (.not.allocated(c6lo)) allocate(c6lo(nw6))
         c6lo(1:nw6)=c(iraw:iraw+nw6-1)
      endif
      l=iraw
      call listio(nin,0,0,c(l),nb,nw)
      l=l+nw
      do while (nb.ne.0)
         call moreio(nin,0,0,c(l),nb,nw)
         l=l+nw
      enddo
      nne=nne+1
      call mrkenr(jmk6,c(iraw+1))
      ehi=c(iraw+1)

   !--law 6.
   else if (law.eq.6) then
      l=iraw
         call contio(nin,0,0,c(l),nb,nw)

   !--law 7.
   else if (law.eq.7) then
      if (nne.ge.1) then
         nw6=nw7tab(c(iraw))
         if (allocated(c6lo)) then
            if (size(c6lo).lt.nw6) deallocate(c6lo)
         endif
         if (.not.allocated(c6lo)) allocate(c6lo(nw6))
         c6lo(1:nw6)=c(iraw:iraw+nw6-1)
      endif
      l=iraw
      call tab2io(nin,0,0,c(l),nb,nw)
      nmu=n2h
      l=l+nw
      do imu=1,nmu
         call tab1io(nin,0,0,c(l),nb,nw)
         l=l+nw
         do while (nb.ne.0)
            call moreio(nin,0,0,c(l),nb,nw)
            l=l+nw
         enddo
      enddo
      call mrkenr(jmk6,c(iraw+1))
      ehi=c(iraw+1)
      nne=nne+1
   endif
   done6=(nne.ge.ne)

   !--compute high values of ebar and dame
   ! laws 1, 2 and 7: when an energy of the grid falls in an interval
   ! next to this table (label 420); the table is in c(iraw) and then
   ! in c6lo.  With a grid of few nodes (second pass of the common
   ! grid) every table below the node was evaluated for nothing.
   ! (DLA, IAEA, 23 Dec 2026)
   if (mth.ne.102.or.irec.eq.0) then
      if (law.eq.1.or.law.eq.2.or.law.eq.7) then
         lhv6=.false.
      else
         call getsix(ehi,fhi,dhi,c(iraw),law,lang,lep,irec)
         lhv6=.true.
      endif
   else
      ztt=int(zat/1000)
      call tabsq6(fhi,dhi,c(iraw),law,lep,ztt,awrt,ehi,c(1))
      lhv6=.true.
   endif
   go to 305

   !--yes.  compute result.
  400 continue
   if (law.ne.3.and.law.ne.6) go to 420
   c(iraw+1)=e
   call getsix(e,f,d,c(iraw),law,lang,lep,irec)
   ebar=f
   yld=pe
   dame=pe*d
   return

   !--yes. interpolate for results
  420 continue
   if (nne.eq.1.and.ne.gt.1) go to 450
   ! values of the two tables of the interval, if not yet computed
   ! (DLA, IAEA, 23 Dec 2026)
   if (.not.lhv6) then
      call getsix(ehi,fhi,dhi,c(iraw),law,lang,lep,irec)
      lhv6=.true.
   endif
   if (.not.llv6) then
      call getsix(elo,flo,dlo,c6lo,law,lang,lep,irec)
      llv6=.true.
   endif
   ! below the first incident energy of the subsection the
   ! values of the first table are used (the LANL code extrapolated
   ! linearly, with possible negative values) (DLA, IAEA, Oct 2026)
   if (e.lt.elo) then
      s=flo
   else
      call terp1(elo,flo,ehi,fhi,e,s,intl)
      ebl6=s
   endif
   if (e.lt.elo) then
      d=dlo
   else
      call terp1(elo,dlo,ehi,dhi,e,d,intl)
   endif
   ! below the first table of a product whose tables start above the
   ! threshold: the first table and its copy at the threshold, as in
   ! the interval above a threshold placeholder (DLA, IAEA, 23 Dec 2026)
   if (lsx6.and.e.lt.elo.and.nne.le.2) call yx6ex(e,s,d)
   ! two-body reactions (law 2): the mean energy and the damage
   ! are computed at every incident energy with the kinematics of
   ! that energy; the angular distribution is the lin-lin
   ! interpolation of the tables below and above, so the two results
   ! are weighted.  The code interpolated lin-lin the mean energy and
   ! the damage computed at the table energies: too low between them
   ! (damage of tables with few energies), and zero in the first
   ! interval where the first table energy is rounded below the
   ! threshold.  Not for the capture recoil (tabsq6 above).
   ! (DLA, IAEA, 18 Dec 2026)
   if (law.eq.2.and.awp.gt.zero.and.&
     .not.(mth.eq.102.and.irec.gt.0)) then
      if (ne.eq.1) then
         call getsix(e,s,d,c(iraw),law,lang,lep,irec)
      else if (allocated(c6lo)) then
         call getsix(e,s,d,c6lo,law,lang,lep,irec)
         if (e.gt.elo.and.ehi.gt.elo) then
            call getsix(e,s2,d2,c(iraw),law,lang,lep,irec)
            w6=(e-elo)/(ehi-elo)
            if (w6.gt.1) w6=1
            s=s+w6*(s2-s)
            d=d+w6*(d2-d)
         endif
      endif
   endif
   ! laws 1 and 7: unit base between the incident energies of the
   ! table, at nodes of each table interval (the code interpolated
   ! the mean energy and the damage of the tables lin-lin, as LANL)
   ! (DLA, IAEA, 19 Dec 2026)
   if ((law.eq.1.or.law.eq.7).and.ne.gt.1.and.allocated(c6lo).and.&
     .not.(mth.eq.102.and.irec.gt.0).and.nne.gt.1) then
      if (e.gt.elo.and.ehi.gt.elo.and.e.lt.ehi.and.xsnow.gt.zero) then
         nru6=nru6+1
         if (nnu6.eq.0.and.nru6.gt.ndir6) call ub6nod
         if (nnu6.eq.0) then
            call ub6ex(e,s,d)
         else
            call ub6int(e,s,d)
         endif
      endif
   endif
   ebar=s
   yld=pe
   ! yield of the product (yld is nu-bar for fission)
   ! (DLA, IAEA, 17 Dec 2026)
   yp6=pe
   if ((mth.ge.18.and.mth.le.21).or.mth.eq.38) then
      matd=math
      mf1=1
      mt1=452
      call hgtyld(e,enext,idis,yld,matd,mf1,mt1,nscr,b,nbmax)
   endif
   if (mth.eq.102.and.irec.gt.0) then
      ! capture recoil from the photon momentum (File 6):
      ! add the neutron kick at the actual incident energy (manual
      ! eq. 210-211); s=yield*<eg**2>/(2Mc**2),
      ! d=yield*<D(eg**2/(2Mc**2))>; one photon: D(neutron + photon kick)
      ! (DLA, IAEA, 5 Oct 2026)
      ip=2
      ir=1
      call terpa(yph,e,enext,idisc,c(1),ip,ir)
      ly1=7+2*nint(c(5))
      lyn=ly1+2*nint(c(6))-2
      if (c(lyn).ge.c(ly1).and.e.gt.c(lyn)*(1+tlx6)) yph=c(lyn+1)
      en102=e/(awr+1)
      if (yph.le.ysing) then
         d=df(en102+s,zt,awr+1,zt,awr)
      else
         d=df(en102,zt,awr+1,zt,awr)+d
      endif
      ! the recoil energy (heating) also includes the
      ! neutron kick, <er> = e/(a+1) + yield*<eg**2>/(2Mc**2)
      ! (DLA, IAEA, Oct 2026)
      ebar=en102+s
   endif
   dame=pe*d
   return

   !--discrete relativistic capture gamma
   430 call hgam102(e,ebar,dame,disc102,c,irec,zp,ap,zt,at)
   yld=1
   return

   !--return zeros outside range of table
  450 continue
   ebar=0
   dame=0
   ! above the last table of a product of an exclusive reaction with
   ! a yield different from zero: the last table is used, with a
   ! message (the code returned zero, as the LANL code; e.g. JEFF-4.0
   ! Th-229 mt102 photons, tables to 20 MeV, reaction to 200 MeV)
   ! (DLA, IAEA, 23 Dec 2026)
   if (lyx6.and.irec.eq.0.and.nne.eq.ne.and.ne.gt.1.and.e.gt.ehi.and.&
     pe.ne.zero.and.xsnow.gt.zero.and.law.ne.3.and.law.ne.6) then
      if (.not.lms6(3)) call yxmes(3,ehi,.false.)
      lms6(3)=.true.
      if (law.ne.7) c(iraw+1)=e
      call getsix(e,f,d,c(iraw),law,lang,lep,irec)
      ebar=f
      yld=pe
      yp6=pe
      dame=pe*d
   endif
   ! capture above the last table of its photons: the recoil (kick of
   ! the neutron at the incident energy + photon kicks) with the last
   ! yield and the last table, as the photons themselves and as groupr
   ! and acer use them there, with a message.  The code gave no recoil
   ! (heating and damage of capture zero), as the LANL code; JEFF-4.0
   ! Th-227 to Th-233: tables to 20 MeV, capture to 30 MeV.
   ! (DLA, IAEA, 23 Dec 2026)
   if (lyx6.and.mth.eq.102.and.irec.gt.0.and.nne.eq.ne.and.ne.gt.1.and.&
     e.gt.ehi.and.xsnow.gt.zero.and.law.eq.1) then
      ip=2
      ir=1
      call terpa(yph,e,enext,idisc,c(1),ip,ir)
      ly1=7+2*nint(c(5))
      lyn=ly1+2*nint(c(6))-2
      if (c(lyn).ge.c(ly1).and.e.gt.c(lyn)*(1+tlx6)) yph=c(lyn+1)
      if (yph.ne.zero) then
         if (.not.lms6(3)) then
            write(strng,'(''mt102: photon tables to'',1p,e11.4,'' ev'')')&
              ehi
            call mess('sixbar',strng,&
              'capture recoil with the last yield and table above it')
         endif
         lms6(3)=.true.
         ztt=int(zat/1000)
         call tabsq6(s,d,c(iraw),law,lep,ztt,awrt,e,c(1))
         en102=e/(awr+1)
         if (yph.le.ysing) then
            d=df(en102+s,zt,awr+1,zt,awr)
         else
            d=df(en102,zt,awr+1,zt,awr)+d
         endif
         ebar=en102+s
         yld=pe
         yp6=pe
         dame=pe*d
      endif
   endif
   return

   contains

      subroutine yx6ex(ex,sx,dx)
      !----------------------------------------------------------------
      ! Mean energy and damage at the incident energy ex below the
      ! first table of a product whose tables start above the
      ! threshold esx6: the first table (cfx6) and its copy with zero
      ! secondary energies (cex6), weighted as ub6ex does above a
      ! threshold placeholder.  (DLA, IAEA, 23 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,sx,dx
      real(kr)::wx,sx2,dx2
      wx=0
      if (elo.gt.esx6) wx=(ex-esx6)/(elo-esx6)
      if (wx.lt.zero) wx=0
      if (wx.gt.1) wx=1
      if (law.ne.7) then
         cex6(2)=ex
         cfx6(2)=ex
      endif
      call getsix(ex,sx,dx,cex6,law,lang,lep,irec)
      call getsix(ex,sx2,dx2,cfx6,law,lang,lep,irec)
      sx=sx+wx*(sx2-sx)
      dx=dx+wx*(dx2-dx)
      return
      end subroutine yx6ex

      subroutine yxmes(k,ex,lcmp)
      !----------------------------------------------------------------
      ! Message for a product whose tables do not cover the range of
      ! the reaction: k=1 yield table starts above, 2 ends below, 3
      ! spectrum tables end below.  (DLA, IAEA, 23 Dec 2026)
      !----------------------------------------------------------------
      integer::k
      real(kr)::ex
      logical::lcmp
      character(60)::s1,s2
      if (k.eq.1) then
         write(s1,'(''mt'',i3,'' product'',i6,'': yield table from'',&
           &1p,e11.4,'' ev'')') mth,nint(zap),ex
         s2='first yield used below it'
         if (lcmp) s2='first yield used below it, spectra from the threshold'
      else if (k.eq.2) then
         write(s1,'(''mt'',i3,'' product'',i6,'': yield table to'',&
           &1p,e11.4,'' ev'')') mth,nint(zap),ex
         s2='last yield used above it'
      else
         write(s1,'(''mt'',i3,'' product'',i6,'': spectra to'',&
           &1p,e11.4,'' ev'')') mth,nint(zap),ex
         s2='last table used above it'
      endif
      call mess('sixbar',s1,s2)
      return
      end subroutine yxmes

      subroutine ub6ex(ex,sx,dx)
      !----------------------------------------------------------------
      ! Mean energy and damage at the incident energy ex inside the
      ! current table interval: the two tables brought to ex (ubtab6).
      ! (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,sx,dx
      integer::kx
      real(kr)::wx,sx2,dx2
      wx=(ex-elo)/(ehi-elo)
      ! laws 3 and 5 (13, 15, 23, 25): logarithmic in the incident energy
      if ((mod(int6f,10).eq.3.or.mod(int6f,10).eq.5).and.elo.gt.zero)&
        wx=log(ex/elo)/log(ehi/elo)
      if (law.eq.7) then
         call ubtab7(c6lo,c(iraw),wx,int6f,c6u1,c6u2,kx)
      else
         call ubtab6(c6lo,c(iraw),wx,int6f,lang,c6u1,c6u2,kx)
         ! the Kalbach slope a (lang=2) at the incident energy ex: h6ddx
         ! and h6dis take the energy from c(2), which was that of each
         ! table; ENDF-102 6.2.3.2 a=a(Ea,Eb,cm), only f0 and r are
         ! tabulated (DLA, IAEA, 22 Dec 2026)
         c6u1(2)=ex
         if (kx.eq.2) c6u2(2)=ex
      endif
      call getsix(ex,sx,dx,c6u1,law,lang,lep,irec)
      if (kx.eq.2) then
         call getsix(ex,sx2,dx2,c6u2,law,lang,lep,irec)
         sx=sx+wx*(sx2-sx)
         dx=dx+wx*(dx2-dx)
      endif
      return
      end subroutine ub6ex

      subroutine ub6par(i,ex,sx,dx)
      !----------------------------------------------------------------
      ! Parabola through the nodes i, i+1, i+2 at ex.
      !----------------------------------------------------------------
      integer::i
      real(kr)::ex,sx,dx
      real(kr)::x1,x2,x3,l1,l2,l3
      x1=enu6(i)
      x2=enu6(i+1)
      x3=enu6(i+2)
      l1=(ex-x2)*(ex-x3)/((x1-x2)*(x1-x3))
      l2=(ex-x1)*(ex-x3)/((x2-x1)*(x2-x3))
      l3=(ex-x1)*(ex-x2)/((x3-x1)*(x3-x2))
      sx=l1*snu6(i)+l2*snu6(i+1)+l3*snu6(i+2)
      dx=l1*dnu6(i)+l2*dnu6(i+1)+l3*dnu6(i+2)
      return
      end subroutine ub6par

      subroutine ub6nod
      !----------------------------------------------------------------
      ! Nodes of the current table interval: the two table energies
      ! (values of the tables themselves), the midpoint and, in every
      ! segment of three nodes not yet converged, its two intermediate
      ! points; a segment is converged when its parabola reproduces
      ! the values computed at the two intermediate points within
      ! tol6 (mean energy and damage).  At most npas6 refinements.
      ! (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      integer::i,n2,ipas,nbad
      logical::cv
      real(kr)::eq1,sq1,dq1,eq3,sq3,dq3,sp,dp,sfl,dfl
      real(kr)::e2(nnu6mx),s2n(nnu6mx),d2n(nnu6mx)
      logical::o2(nnu6mx)
      enu6(1)=elo
      snu6(1)=flo
      dnu6(1)=dlo
      enu6(3)=ehi
      snu6(3)=fhi
      dnu6(3)=dhi
      enu6(2)=(elo+ehi)/2
      call ub6ex(enu6(2),snu6(2),dnu6(2))
      nnu6=3
      oku6(1)=.false.
      sfl=flr6*max(abs(flo),abs(fhi),abs(snu6(2)))
      dfl=flr6*max(abs(dlo),abs(dhi),abs(dnu6(2)))
      do ipas=1,npas6
         nbad=0
         do i=1,nnu6-2,2
            if (.not.oku6(i)) nbad=nbad+1
         enddo
         if (nbad.eq.0) exit
         if (nnu6+2*nbad.gt.nnu6mx) exit
         n2=0
         do i=1,nnu6-2,2
            if (oku6(i)) then
               e2(n2+1:n2+2)=enu6(i:i+1)
               s2n(n2+1:n2+2)=snu6(i:i+1)
               d2n(n2+1:n2+2)=dnu6(i:i+1)
               o2(n2+1)=.true.
               n2=n2+2
            else
               eq1=(enu6(i)+enu6(i+1))/2
               call ub6ex(eq1,sq1,dq1)
               call ub6par(i,eq1,sp,dp)
               cv=abs(sq1-sp).le.tol6*abs(sq1)+sfl.and.&
                 abs(dq1-dp).le.tol6*abs(dq1)+dfl
               eq3=(enu6(i+1)+enu6(i+2))/2
               call ub6ex(eq3,sq3,dq3)
               call ub6par(i,eq3,sp,dp)
               cv=cv.and.abs(sq3-sp).le.tol6*abs(sq3)+sfl.and.&
                 abs(dq3-dp).le.tol6*abs(dq3)+dfl
               e2(n2+1)=enu6(i)
               s2n(n2+1)=snu6(i)
               d2n(n2+1)=dnu6(i)
               e2(n2+2)=eq1
               s2n(n2+2)=sq1
               d2n(n2+2)=dq1
               e2(n2+3)=enu6(i+1)
               s2n(n2+3)=snu6(i+1)
               d2n(n2+3)=dnu6(i+1)
               e2(n2+4)=eq3
               s2n(n2+4)=sq3
               d2n(n2+4)=dq3
               o2(n2+1)=cv
               o2(n2+3)=cv
               n2=n2+4
            endif
         enddo
         n2=n2+1
         e2(n2)=enu6(nnu6)
         s2n(n2)=snu6(nnu6)
         d2n(n2)=dnu6(nnu6)
         nnu6=n2
         enu6(1:n2)=e2(1:n2)
         snu6(1:n2)=s2n(1:n2)
         dnu6(1:n2)=d2n(1:n2)
         oku6(1:n2)=o2(1:n2)
      enddo
      return
      end subroutine ub6nod

      subroutine ub6int(ex,sx,dx)
      !----------------------------------------------------------------
      ! Value at ex from the nodes: parabola of its segment, or the
      ! straight line between the two nearest nodes where the segment
      ! did not converge.  (DLA, IAEA, 19 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ex,sx,dx
      integer::i,j
      real(kr)::t
      i=1
      do while (i.lt.nnu6-2.and.ex.gt.enu6(i+2))
         i=i+2
      enddo
      if (oku6(i)) then
         call ub6par(i,ex,sx,dx)
      else
         j=i
         if (ex.gt.enu6(i+1)) j=i+1
         t=(ex-enu6(j))/(enu6(j+1)-enu6(j))
         sx=snu6(j)+t*(snu6(j+1)-snu6(j))
         dx=dnu6(j)+t*(dnu6(j+1)-dnu6(j))
      endif
      return
      end subroutine ub6int

   end subroutine sixbar

   subroutine mrkenr(j,e)
   !-------------------------------------------------------------------
   ! Incident energy of a table of the subsection j of File 6: that of
   ! the threshold for the placeholders in the list of mrktab.
   ! (DLA, IAEA, 21 Dec 2026)
   !-------------------------------------------------------------------
   integer::j,i
   real(kr)::e
   do i=1,nmrk
      if (jmrk(i).eq.j.and.abs(e-emrk(i)).le.1.e-10_kr*e) then
         e=smrk(i)
         return
      endif
   enddo
   return
   end subroutine mrkenr

   subroutine mrk5(ne,t)
   !-------------------------------------------------------------------
   ! Threshold placeholders of a tabulated subsection of File 5 (see
   ! mrkchn of endf): the incident energies t(1,ie) of the table of
   ! conbar become that of the threshold; the spectra are stored after
   ! the ne entries.  (DLA, IAEA, 21 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides mrkchn
   integer::ne
   real(kr)::t(*)
   integer::ie,l,i1,i2
   real(kr)::en(ne),wd(ne),sl(ne),es
   logical::lch
   l=3*ne
   sl=0
   do ie=1,ne
      en(ie)=t(3*(ie-1)+1)
      wd(ie)=t(l+5+2*nint(t(l+5))+2*nint(t(l+6)))&
        -t(l+7+2*nint(t(l+5)))
      l=l+6+2*nint(t(l+5))+2*nint(t(l+6))
   enddo
   call mrkchn(ne,en,wd,sl,e0mk,thrwid,i1,i2,es,lch)
   if (.not.lch) return
   call mrkmes(en(i1),en(i2),es,en(i2+1),1)
   ! mean energy and damage of the last one: those at the threshold
   t(3*(i2-1)+2)=t(3*(i1-1)+2)
   t(3*(i2-1)+3)=t(3*(i1-1)+3)
   do ie=i1,i2
      t(3*(ie-1)+1)=es*(1-1.e-8_kr*(i2-ie))
   enddo
   return
   end subroutine mrk5

   subroutine mrkmes(e1,e2,es,er,izap)
   !-------------------------------------------------------------------
   ! Line in the output for the placeholders moved to the threshold.
   ! (DLA, IAEA, 21 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf   ! provides mth
   real(kr)::e1,e2,es,er
   integer::izap
   write(nsyso,'('' mt'',i3,'' product'',i6,'': threshold tables from'',&
     &1p,e11.4,'' to'',e11.4,'' ev, spectra interpolated from'',e11.4,&
     &'' to'',e11.4)') mth,izap,e1,e2,es,er
   return
   end subroutine mrkmes

   subroutine mrktab(nin,nk)
   !-------------------------------------------------------------------
   ! Read the nk subsections of a section of File 6 (head record
   ! already read) and list the threshold placeholders of the laws 1
   ! and 7 that are above the threshold (see mrkchn of endf); only the
   ! ends of each table are needed.  (DLA, IAEA, 21 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides mess
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,nk
   ! internals
   integer::ik,law,izap,nb,nw,ne,ie,int,nmu,imu,k1,k2,k,n0,i1,i2,m,nd
   real(kr)::es,x1,x2,w1,w2,sl
   logical::lch
   real(kr)::b(1000)
   real(kr),dimension(:),allocatable::en,wd,sln
   nmrk=0
   do ik=1,nk
      call tab1io(nin,0,0,b,nb,nw)
      law=nint(b(4))
      izap=nint(b(1))
      do while (nb.ne.0)
         call moreio(nin,0,0,b,nb,nw)
      enddo
      if (law.ne.1.and.law.ne.7) then
         call skip6(nin,0,0,b,law)
         cycle
      endif
      call tab2io(nin,0,0,b,nb,nw)
      ne=nint(b(6))
      int=nint(b(8))
      allocate(en(ne),wd(ne),sln(ne))
      do ie=1,ne
         nmu=1
         if (law.eq.7) then
            call tab2io(nin,0,0,b,nb,nw)
            en(ie)=b(2)
            nmu=nint(b(6))
         endif
         w1=1.e30_kr
         w2=-1.e30_kr
         do imu=1,nmu
            ! k1, k2: words of the first and last secondary energies
            if (law.eq.1) then
               call listio(nin,0,0,b,nb,nw)
               en(ie)=b(2)
               m=nint(b(5))/max(nint(b(6)),1)
               k1=6+m*nint(b(3))+1
               k2=6+m*(nint(b(6))-1)+1
               if (nint(b(6)).le.nint(b(3))) k1=0
            else
               call tab1io(nin,0,0,b,nb,nw)
               k1=6+2*nint(b(5))+1
               k2=6+2*nint(b(5))+2*nint(b(6))-1
            endif
            x1=0
            x2=-1
            n0=0
            ! intensity of the discrete lines
            nd=0
            if (law.eq.1) nd=nint(b(3))
            sl=0
            do
               do k=1,nd
                  if (8+m*(k-1).gt.n0.and.&
                    8+m*(k-1).le.n0+nw) sl=sl+b(8+m*(k-1)-n0)
               enddo
               if (k1.gt.n0.and.k1.le.n0+nw) x1=b(k1-n0)
               if (k1.gt.0.and.k2.gt.n0.and.k2.le.n0+nw) x2=b(k2-n0)
               n0=n0+nw
               if (nb.eq.0) exit
               call moreio(nin,0,0,b,nb,nw)
            enddo
            w1=min(w1,x1)
            w2=max(w2,x2)
         enddo
         wd(ie)=w2-w1
         sln(ie)=sl
      enddo
      if (int.ne.1) then
         call mrkchn(ne,en,wd,sln,e0mk,thrwid,i1,i2,es,lch)
         if (lch) then
            call mrkmes(en(i1),en(i2),es,en(i2+1),izap)
            do ie=i1,i2
               if (nmrk.lt.nmrkmx) then
                  nmrk=nmrk+1
                  jmrk(nmrk)=ik
                  emrk(nmrk)=en(ie)
                  smrk(nmrk)=es*(1-1.e-8_kr*(i2-ie))
               endif
            enddo
         endif
      endif
      deallocate(en,wd,sln)
   enddo
   return
   end subroutine mrktab

   subroutine getsix(e,ebar,dame,c,law,lang,lep,irec)
   !-------------------------------------------------------------------
   ! Compute ebar and dame for one particular incident energy
   ! using data in ENDF-6 File 6 format.  For irec.eq.0, return the
   ! numbers for the emitted particle.  For irec.gt.0, return the
   ! numbers for the recoil due to a single emission of the particle.
   !-------------------------------------------------------------------
   use mathm ! provides legndr,legpos,legfit,legtlt
   use endf ! provides terp1 (DLA, IAEA, 19 Oct 2026)
   use util ! provides mess (DLA, IAEA, 18 Dec 2026)
   use physics, only: amassn,amu,clight,ev ! (DLA, IAEA, 21 Dec 2026)
   ! externals
   integer::law,lang,lep,irec
   real(kr)::e,ebar,dame,c(*)
   ! internals
   integer::nl,l,i,nd,na,nep,ncyc,iq,ia,nld,il,nmu,imu
   integer::nr,np,next,ibase,iint
   real(kr)::zp,zt,ap,at,summ,epnext,el,fl,dy,da,xm
   integer::ilab6
   real(kr)::epn,ym,test,en,f,f1,h,d,xl,yl,xx,yy,xxe
   real(kr)::x2,zpp,ztt,b,er,t1,t2,thresh,beta
   ! photons given in the centre of mass (DLA, IAEA, 21 Dec 2026)
   logical::cmph
   integer::jmu
   integer,save::ncmph=0
   real(kr)::bcm,gcm,emn,pcm,ecm,yh,yhl,amu1,amu0,gmu
   real(kr)::afact,arec,u,e2,ul,dl,hl,f2
   integer::lt6,it6
   real(kr)::xa,ya,xb,yb
   real(kr)::x(10),y(10,2)
   integer::ig7
   real(kr)::xg7,fg7,eg7,wg7
   real(kr)::term(2)
   real(kr)::p(65)
   integer,parameter::nq=64
   ! negative values of an expansion (DLA, IAEA, 20 Dec 2026)
   integer::kept,nneg,nx
   real(kr)::tl(5),area,fq(nqn),fl6(65),xn(nqn),wn(nqn)
   real(kr),dimension(64),parameter::qp=(/&
     -9.99305042E-01_kr,-9.96340117E-01_kr,-9.91013371E-01_kr,&
     -9.83336254E-01_kr,-9.73326828E-01_kr,-9.61008800E-01_kr,&
     -9.46411375E-01_kr,-9.29569172E-01_kr,-9.10522137E-01_kr,&
     -8.89315446E-01_kr,-8.65999398E-01_kr,-8.40629296E-01_kr,&
     -8.13265315E-01_kr,-7.83972359E-01_kr,-7.52819907E-01_kr,&
     -7.19881850E-01_kr,-6.85236313E-01_kr,-6.48965471E-01_kr,&
     -6.11155355E-01_kr,-5.71895646E-01_kr,-5.31279464E-01_kr,&
     -4.89403146E-01_kr,-4.46366017E-01_kr,-4.02270158E-01_kr,&
     -3.57220158E-01_kr,-3.11322872E-01_kr,-2.64687162E-01_kr,&
     -2.17423644E-01_kr,-1.69644420E-01_kr,-1.21462819E-01_kr,&
     -7.29931218E-02_kr,-2.43502927E-02_kr, 2.43502927E-02_kr,&
      7.29931218E-02_kr, 1.21462819E-01_kr, 1.69644420E-01_kr,&
      2.17423644E-01_kr, 2.64687162E-01_kr, 3.11322872E-01_kr,&
      3.57220158E-01_kr, 4.02270158E-01_kr, 4.46366017E-01_kr,&
      4.89403146E-01_kr, 5.31279464E-01_kr, 5.71895646E-01_kr,&
      6.11155355E-01_kr, 6.48965471E-01_kr, 6.85236313E-01_kr,&
      7.19881850E-01_kr, 7.52819907E-01_kr, 7.83972359E-01_kr,&
      8.13265315E-01_kr, 8.40629296E-01_kr, 8.65999398E-01_kr,&
      8.89315446E-01_kr, 9.10522137E-01_kr, 9.29569172E-01_kr,&
      9.46411375E-01_kr, 9.61008800E-01_kr, 9.73326828E-01_kr,&
      9.83336254E-01_kr, 9.91013371E-01_kr, 9.96340117E-01_kr,&
      9.99305042E-01_kr/)
   real(kr),dimension(64),parameter::qw=(/&
      1.78328072E-03_kr, 4.14703326E-03_kr, 6.50445797E-03_kr,&
      8.84675983E-03_kr, 1.11681395E-02_kr, 1.34630479E-02_kr,&
      1.57260305E-02_kr, 1.79517158E-02_kr, 2.01348232E-02_kr,&
      2.22701738E-02_kr, 2.43527026E-02_kr, 2.63774697E-02_kr,&
      2.83396726E-02_kr, 3.02346571E-02_kr, 3.20579284E-02_kr,&
      3.38051618E-02_kr, 3.54722133E-02_kr, 3.70551285E-02_kr,&
      3.85501532E-02_kr, 3.99537411E-02_kr, 4.12625632E-02_kr,&
      4.24735151E-02_kr, 4.35837245E-02_kr, 4.45905582E-02_kr,&
      4.54916279E-02_kr, 4.62847966E-02_kr, 4.69681828E-02_kr,&
      4.75401657E-02_kr, 4.79993886E-02_kr, 4.83447622E-02_kr,&
      4.85754674E-02_kr, 4.86909570E-02_kr, 4.86909570E-02_kr,&
      4.85754674E-02_kr, 4.83447622E-02_kr, 4.79993886E-02_kr,&
      4.75401657E-02_kr, 4.69681828E-02_kr, 4.62847966E-02_kr,&
      4.54916279E-02_kr, 4.45905582E-02_kr, 4.35837245E-02_kr,&
      4.24735151E-02_kr, 4.12625632E-02_kr, 3.99537411E-02_kr,&
      3.85501532E-02_kr, 3.70551285E-02_kr, 3.54722133E-02_kr,&
      3.38051618E-02_kr, 3.20579284E-02_kr, 3.02346571E-02_kr,&
      2.83396726E-02_kr, 2.63774697E-02_kr, 2.43527026E-02_kr,&
      2.22701738E-02_kr, 2.01348232E-02_kr, 1.79517158E-02_kr,&
      1.57260305E-02_kr, 1.34630479E-02_kr, 1.11681395E-02_kr,&
      8.84675983E-03_kr, 6.50445797E-03_kr, 4.14703326E-03_kr,&
      1.78328072E-03_kr/)
   real(kr),parameter::tol=0.02e0_kr
   real(kr),parameter::small=1.e-8_kr
   real(kr),parameter::emax=1.e10_kr
   integer,parameter::imax=10
   real(kr),parameter::zero=0
   real(kr),parameter::one=1
   ! kick of charged particles not described, after the neutron of this
   ! subsection (rec6cm, mu6, dfk6) (DLA, IAEA, 24 Dec 2026)
   logical::lk6
   real(kr)::uk6
   ! polynomial through the values at the 8 Gauss nodes, at the cosines
   ! of mu6 (DLA, IAEA, 25 Dec 2026)
   real(kr),save::lg6(ng8,64)
   logical,save::llg6=.false.

   !--branch to appropriate law
   lk6=.false.
   uk6=0
   zp=int(zap/1000)
   zt=int(zat/1000)
   if (irec.gt.0) zp=zt-zp
   ap=awp
   if (irec.gt.0) ap=awrt+1-awp
   at=awrt
   if (law.eq.7) go to 510
   if (law.eq.1.and.lct.eq.1) go to 400
   if (law.eq.1.and.lct.eq.3.and.zap.gt.2004) go to 400
   if (law.eq.1.and.zap.eq.0.) go to 400
   if (law.eq.2.or.law.eq.3) go to 450
   if (law.eq.6) lang=0

   !--one-particle recoil (irec>0) from cm data (law 1 in
   !--the cm system, law 6): exact integration over the cm energy and
   !--cosine of the emitted particle, with the lab recoil energy of each
   !--(e',mu) pair.  The original code (below) integrated over the lab
   !--energy with the mean lab cosine, i.e. D(E_R(<mu>)) instead of
   !--<D(E_R(mu))>, which overestimates the damage (D is concave):
   !--+1 to +10% for the mt91 recoil of Ti-48, V-51, Cu-63 at 5-20 MeV.
   !--ebar (heating) is unchanged within the numerical accuracy.
   ! (DLA, IAEA, Oct 2026)
   if (irec.gt.0.and.(law.eq.1.or.law.eq.6)) then
      ilab6=0
      call rec6cm
      return
   endif

   !--emitted product itself (irec=0) from cm data (law 1 in
   !--the cm system, law 6): the same exact integration over the cm
   !--energy and cosine, with the lab energy of the product for each
   !--(e',w) pair, el = awp/2*(vc**2+u**2+2*vc*u*w), u=sqrt(2e'/awp).
   !--The original adaptive integration over the lab energy (below,
   !--no longer used) could skip the peak of narrow distributions:
   !--errors of more than 10% at 11% of the table energies of the
   !--residuals of Cr and Fe (e.g. ENDF/B-VIII.1 Fe-56 mt16 residual:
   !--normalization 1.02, 1.07 and 0.29 at 19, 20 and 21 MeV).
   ! (DLA, IAEA, Oct 2026)
   if (irec.eq.0.and.(law.eq.1.or.law.eq.6)) then
      ilab6=1
      call rec6cm
      return
   endif

   !--law 1 in the cm system.
   !--adaptive integration over lab energy (original code; not reached
   !--see rec6cm). (DLA, IAEA, Oct 2026)
   nl=1
   if (irec.gt.0) nl=2
   summ=0
   ebar=0
   dame=0
   x(2)=0
   call h6cm(x(2),epnext,term,nl,lang,lep,c)
   do l=1,nl
      y(2,l)=term(l)
   enddo
   el=x(2)*y(2,1)
   fl=0
  120 continue
   x(1)=epnext
   call h6cm(x(1),epnext,term,nl,lang,lep,c)
   do l=1,nl
      y(1,l)=term(l)
   enddo
   i=2
   dy=(y(1,1)+y(2,1))/10000
  140 continue
   if (i.eq.imax) go to 190
   da=(x(i-1)-x(i))*(y(i-1,1)+y(i,1))/2
   if (da.lt.small) go to 190
   xm=(x(i-1)+x(i))/2
   if (xm.ge.x(i-1).or.xm.le.x(i)) go to 190
   epn=x(i)
   call h6cm(xm,epn,term,nl,lang,lep,c)
   ym=(y(i-1,1)+y(i,1))/2
   test=2*tol*abs(ym)+2*dy
   if (abs(term(1)-ym).gt.test) go to 160
   go to 190
   ! fails test
  160 continue
   i=i+1
   x(i)=x(i-1)
   do l=1,nl
      y(i,l)=y(i-1,l)
   enddo
   x(i-1)=xm
   do l=1,nl
      y(i-1,l)=term(l)
   enddo
   go to 140
   ! passes test
  190 continue
   if (i.eq.1) go to 220
   summ=summ+(x(i-1)-x(i))*(y(i-1,1)+y(i,1))/2
   if (irec.le.0) then
      en=y(i-1,1)*x(i-1)
      ebar=ebar+(x(i-1)-x(i))*(en+el)/2
      f=y(i-1,1)*df(x(i-1),zp,ap,zt,at)
      dame=dame+(x(i-1)-x(i))*(f+fl)/2
   else
      f1=0
      if (y(i-1,1).ne.zero) f1=y(i-1,2)/y(i-1,1)
      en=(e-2*sqrt(e*awp*x(i-1))*f1+awp*x(i-1))/(awrt+1-awp)
      f=y(i-1,1)*df(en,zp,ap,zt,at)
      en=en*y(i-1,1)
      ebar=ebar+(x(i-1)-x(i))*(en+el)/2
      dame=dame+(x(i-1)-x(i))*(f+fl)/2
   endif
   el=en
   fl=f
   i=i-1
   if (i.gt.1) go to 140
   test=emax-emax/100
   if (epnext.ge.test) go to 190
   x(2)=x(1)
   do l=1,nl
      y(2,l)=y(1,l)
   enddo
   go to 120
  220 continue
   return

   !--law 1 for lab system.
   !--trapazoidal energy integration, and
   !--gauss-legendre angle integration, if needed.
  400 continue
   ebar=0
   dame=0
   nd=nint(c(3))
   ! recoil generated from the only product given, the neutron (lab
   ! data), of a reaction that also emits charged particles: damage
   ! after their emission at every energy and cosine of the neutron
   ! (DLA, IAEA, 24 Dec 2026)
   lk6=lcp6.and.irec.gt.0.and.law.eq.1.and.ncpk.gt.0.and.&
     nncp.eq.1.and.nint(zap).eq.1
   if (lk6) kcp6=1
   na=nint(c(4))
   nep=nint(c(6))
   ncyc=na+2
   ! photons given in the centre of mass (lct=2, or lct=3: a photon is
   ! a light particle) are moved to the laboratory: a photon of cm
   ! energy e' and cosine mu' has the lab energy gamma e' (1 + beta mu'),
   ! beta and gamma of the centre of mass (relativistic), so the mean
   ! energy is gamma (<e'> + beta <e' mu'>); they were taken as lab
   ! energies (also in the LANL code) (DLA, IAEA, 21 Dec 2026)
   cmph=zap.eq.zero.and.irec.eq.0.and.(lct.eq.2.or.lct.eq.3)
   bcm=0
   gcm=1
   if (cmph) then
      emn=amassn*amu*clight*clight/ev
      pcm=sqrt(e*(e+2*emn))
      ecm=e+emn+awrt*emn
      bcm=pcm/ecm
      gcm=ecm/sqrt((ecm-pcm)*(ecm+pcm))
      if (ncmph.eq.0) then
         ncmph=1
         call mess('getsix','mf6 photons given in the centre of mass',&
           'moved to the laboratory (gamma, beta of the cm)')
      endif
   endif
   h=0
   d=0
   xl=0
   yl=0
   yhl=0
   el=0
   fl=0
   do i=1,nep
      l=7+ncyc*(i-1)
      xx=abs(c(l))
      ! primary photons (discrete e'<0, ENDF-102 6.2.3): the energy
      ! is |e'|+e*awr/(awr+1) where the file gives the binding part;
      ! |e'| alone was used (also in the LANL code) (DLA, IAEA, 18 Dec 2026)
      if (i.le.nd.and.zap.eq.zero) then
         if (c(l).lt.zero) then
            if (lpsh6) xx=xx+e*awrt/(awrt+1)
            if (npm6.eq.0) then
               npm6=1
               if (lpsh6) then
                  call mess('getsix',&
                    'mf6 primary photons (e''<0) taken at',&
                    '|e''|+e*awr/(awr+1)')
               else
                  call mess('getsix',&
                    'mf6 primary photons (e''<0) taken at |e''|',&
                    'ENDF/B-VIII.1 convention')
               endif
            endif
         endif
      endif
      yy=c(l+1)
      x2=xx
      ! weight of the energy: f0 + beta f1 for cm photons
      ! (DLA, IAEA, 21 Dec 2026)
      yh=yy
      if (cmph.and.na.gt.0) then
         if (lang.eq.1) then
            yh=yy+bcm*c(l+2)
         else if (lang.ge.11) then
            ! tabulated cosines: mean cosine of the table, lin-lin
            amu1=0
            amu0=0
            do jmu=1,na/2-1
               gmu=c(l+2*jmu+2)-c(l+2*jmu)
               amu0=amu0+gmu*(c(l+2*jmu+1)+c(l+2*jmu+3))/2
               amu1=amu1+gmu*(c(l+2*jmu)*(2*c(l+2*jmu+1)+&
                 c(l+2*jmu+3))+c(l+2*jmu+2)*(c(l+2*jmu+1)+&
                 2*c(l+2*jmu+3)))/6
            enddo
            if (amu0.gt.zero) yh=yy*(1+bcm*amu1/amu0)
         endif
      endif
      if (irec.eq.0) then
         en=yh*xx
         zpp=int(zap/1000)
         ztt=int(zat/1000)
         f2=df(xx,zpp,awp,ztt,awrt)
         f=yy*f2
      else
         en=0
         f=0
         ! the damage uses the distribution without negative values
         ! that keeps the moments of the expansion (legpos); the
         ! energy depends on the mean cosine only
         ! (DLA, IAEA, 20 Dec 2026)
         nneg=0
         do iq=1,nq
            b=0
            call legndr(qp(iq),p,na)
            do ia=1,na+1
               b=b+(2*ia-1)*c(l+ia)*p(ia)/2
            enddo
            if (yy.ne.zero) b=b/yy
            fq(iq)=b
            if (b.lt.zero) nneg=nneg+1
         enddo
         kept=-1
         nx=nq
         xn(1:nq)=qp
         wn(1:nq)=qw
         if (nneg.gt.0) call legfit(c(l+1),na+1,tl,kept,area)
         if (kept.ge.0) then
            nx=nqn
            xn=xqn
            wn=wqn
            do iq=1,nqn
               call legndr(xqn(iq),p,na)
               b=0
               do ia=1,na+1
                  b=b+(2*ia-1)*c(l+ia)*p(ia)/2
               enddo
               fq(iq)=b/yy
            enddo
         endif
         do iq=1,nx
            b=fq(iq)
            er=(e-2*sqrt(e*awp*xx)*xn(iq)+awp*xx)/(awrt+1-awp)
            if (kept.eq.0) b=legtlt(b,xn(iq),tl)
            en=en+wn(iq)*b*er
            if (kept.gt.0) b=legtlt(b,xn(iq),tl)
            if (lk6) then
               ! energy left after the neutron of lab energy xx and
               ! the nucleus that recoils with er (DLA, IAEA, 24 Dec 2026)
               f=f+wn(iq)*b*cpkdam(er,e+qcpk-xx-er)
            else
               f=f+wn(iq)*b*df(er,zp,ap,zt,at)
            endif
         enddo
         x2=en
         en=en*yy
         f2=f
         f=f*yy
      endif
      if (i.le.nd) then
         h=h+en
         d=d+f
      else if (i.eq.nd+1) then
         xl=xx
         yl=yy
         yhl=yh
         el=en
         fl=f
      else
         if (lep.eq.1) t1=x2*yhl+el
         if (lep.gt.1) t1=en+el
         ! lin-lin f (lep=2), emitted particle: exact integral of
         ! e'*f, (b-a)*(fa*(2a+b)+fb*(a+2b))/6, instead of the trapezoid
         ! of e'*f (DLA, IAEA, 2 Nov 2026)
         if (lep.gt.1.and.irec.eq.0)&
           t1=(yhl*(2*xl+xx)+yh*(xl+2*xx))/3
         h=h+(xx-xl)*t1/2
         if (lep.eq.1) t2=f2*yl+fl
         if (lep.gt.1) t2=f+fl
         ! damage of a product given in the laboratory system: the
         ! integral of f(e')*D(e') with 8 Gauss-Legendre points per
         ! interval of the file (f histogram or lin-lin), as rec6cm
         ! and law 7 do.  The trapezoid on the grid of the file (also
         ! in the LANL code) is too low, D being concave: up to -47%
         ! for one spectrum, MT444 of the files extended to 150-200
         ! MeV 5 to 27% low at 150 MeV.  The recoil generated by the
         ! one-particle approximation (irec>0) is left as it was.
         ! (DLA, IAEA, 18 Dec 2026)
         if (irec.eq.0.and.zpp.gt.zero.and.xx.gt.xl) then
            do ig7=1,ng8
               xg7=xl+(xx-xl)*(1+g8x(ig7))/2
               fg7=yl
               if (lep.gt.1) fg7=yl+(yy-yl)*(xg7-xl)/(xx-xl)
               d=d+(xx-xl)*g8w(ig7)/2*fg7*df(xg7,zpp,awp,ztt,awrt)
            enddo
         else
            d=d+(xx-xl)*t2/2
         endif
         xl=xx
         yl=yy
         yhl=yh
         el=en
         fl=f
      endif
   enddo
   ebar=h
   if (cmph) ebar=gcm*h
   dame=d
   return

   !--laws 2 and 3.
   !--discrete-level scattering
  450 continue
   ebar=0
   dame=0
   lang=0
   if (law.eq.2) lang=nint(c(3))
   nld=0
   if (law.eq.2) nld=nint(c(6))
   thresh=((awrt+1)/awrt)*(-q)
   if (e.lt.thresh) return
   beta=sqrt(awrt*(awrt+1-awp)*(1-thresh/e)/awp)
   afact=awp/(1+awrt)**2
   arec=awp/(awrt+1-awp)
   if (lang.eq.0) then
      ! legendre coefficients
      ! uses gauss-legendre integration for damage
      f1=0
      if (law.ne.3) f1=c(7)
      if (irec.gt.0) then
         f1=-f1
         beta=arec*beta
         afact=afact/arec
      endif
      ebar=afact*e*(1+2*beta*f1+beta*beta)
      if (idame.eq.0) return
      ! expansion with negative values: damage of the distribution
      ! without them that keeps its moments (DLA, IAEA, 20 Dec 2026)
      kept=-1
      if (law.ne.3) then
         nneg=0
         do iq=1,nq
            call legndr(qp(iq),p,nld)
            fq(iq)=one/2
            do il=1,nld
               fq(iq)=fq(iq)+(2*il+1)*c(6+il)*p(il+1)/2
            enddo
            if (fq(iq).lt.zero) nneg=nneg+1
         enddo
         if (nneg.gt.0) then
            fl6(1)=1
            do il=1,nld
               fl6(il+1)=c(6+il)
            enddo
            call legfit(fl6,nld+1,tl,kept,area)
         endif
      endif
      nx=nq
      xn(1:nq)=qp
      wn(1:nq)=qw
      if (kept.ge.0) then
         nx=nqn
         xn=xqn
         wn=wqn
         do iq=1,nqn
            call legndr(xqn(iq),p,nld)
            fq(iq)=one/2
            do il=1,nld
               fq(iq)=fq(iq)+(2*il+1)*c(6+il)*p(il+1)/2
            enddo
         enddo
      endif
      do iq=1,nx
         ! f is the angular distribution of the emitted
         ! particle, evaluated at the particle cm cosine u; the recoil
         ! energy e2 uses the recoil cosine -u, i.e. f_R(-u)=f_p(u).
         ! The original code changed the sign of u before computing f,
         ! so the recoil was given the particle distribution itself
         ! (forward-peaked scattering gave the damage of backward
         ! scattering); ebar (heating) was correct. (DLA, IAEA, Oct 2026)
         u=xn(iq)
         f=one/2
         if (law.ne.3) f=fq(iq)
         if (kept.ge.0) f=legtlt(f,u,tl)
         if (irec.gt.0) u=-u
         e2=afact*e*(1+2*beta*u+beta*beta)
         ! recoil that breaks up: damage of its fragments
         ! (DLA, IAEA, 19 Dec 2026)
         if (lbk6.and.irec.gt.0) then
            dame=dame+wn(iq)*f*brkdam(e2,ebk6,zt,at)
         else
            dame=dame+wn(iq)*f*df(e2,zp,ap,zt,at)
         endif
      enddo
   else if (lang.ne.12) then
      ! tabulated distribution with lang=11 (histogram) or 13-15:
      ! integration with the law of the table (DLA, IAEA, 19 Oct 2026);
      ! the trapezoidal rule below treated every table as lin-lin.
      ! Each interval [x1,x2] of the emitted-particle cosine s is
      ! divided in nsb pieces (1 for a histogram, the value f(x1) on
      ! the whole interval; 16 for lang=13-15, f from terp1); the
      ! recoil (irec>0) uses the cosine u=-s.
      nmu=nint(c(6))
      if (irec.gt.0) then
         beta=arec*beta
         afact=afact/arec
      endif
      lt6=lang-10
      do imu=1,nmu-1
         xa=c(5+2*imu)
         ya=c(6+2*imu)
         xb=c(7+2*imu)
         yb=c(8+2*imu)
         if (xb.le.xa) cycle
         it6=lt6
         if ((it6.eq.3.or.it6.eq.5).and.(xa.le.zero.or.xb.le.zero)) it6=2
         if ((it6.eq.4.or.it6.eq.5).and.(ya.le.zero.or.yb.le.zero)) it6=2
         if (it6.lt.1.or.it6.gt.5) it6=2
         ! 8-point Gauss-Legendre in every cosine interval, with the
         ! law of the table (it was the trapezoid, with 16 steps for
         ! the logarithmic laws) (DLA, IAEA, 18 Dec 2026)
         do ig7=1,ng8
            xg7=(xa+xb)/2+g8x(ig7)*(xb-xa)/2
            fg7=ya
            if (it6.gt.1) call terp1(xa,ya,xb,yb,xg7,fg7,it6)
            u=xg7
            if (irec.gt.0) u=-xg7
            e2=afact*e*(1+2*beta*u+beta*beta)
            ebar=ebar+g8w(ig7)*(xb-xa)/2*fg7*e2
            if (lbk6.and.irec.gt.0) then
               dame=dame+g8w(ig7)*(xb-xa)/2*fg7*brkdam(e2,ebk6,zt,at)
            else
               dame=dame+g8w(ig7)*(xb-xa)/2*fg7*df(e2,zp,ap,zt,at)
            endif
         enddo
      enddo
   else
      ! tabulated distribution
      ! uses trapazoidal integration for heat and damage
      nmu=nint(c(6))
      if (irec.gt.0) then
         beta=arec*beta
         afact=afact/arec
      endif
      el=0
      fl=0
      ul=0
      do imu=1,nmu
         l=6+2*imu-1
         if (irec.gt.0) l=6+2*nmu-2*imu+1
         u=c(l)
         if (irec.gt.0) u=-u
         yy=c(l+1)
         ! 8-point Gauss-Legendre in every cosine interval, the
         ! distribution linear in the cosine (it was the trapezoid)
         ! (DLA, IAEA, 18 Dec 2026)
         if (imu.gt.1.and.u.gt.ul) then
            do ig7=1,ng8
               xg7=(ul+u)/2+g8x(ig7)*(u-ul)/2
               fg7=yl+(yy-yl)*(xg7-ul)/(u-ul)
               e2=afact*e*(1+2*beta*xg7+beta*beta)
               ebar=ebar+g8w(ig7)*(u-ul)/2*fg7*e2
               if (lbk6.and.irec.gt.0) then
                  dame=dame+g8w(ig7)*(u-ul)/2*fg7*brkdam(e2,ebk6,zt,at)
               else
                  dame=dame+g8w(ig7)*(u-ul)/2*fg7*df(e2,zp,ap,zt,at)
               endif
            enddo
         endif
         ul=u
         yl=yy
      enddo
   endif
   return

   !--law 7.
   !--trapazoidal integration over energy for each angle
   !--then trapazoidal integration over angle
  510 continue
   ! law 7 (lab angle-energy): integral over e' of each cosine table
   ! with the interpolation law of the table, 8-point Gauss-Legendre in
   ! every e' interval: exact for the heating of the emitted particle
   ! (histogram or linear f times e'); damage and the one-particle
   ! recoil energy (irec>0) evaluated at the Gauss points.  The LANL
   ! code used the energy of the left end of each interval for
   ! histograms and the trapezoid of e'*f for lin-lin data, which
   ! underestimated the mean energies of the mt5 particles: FENDL-3.2d
   ! Mo-92 at 150 MeV p 22.63 instead of 23.87 MeV (-5.2 %), alpha
   ! -7.2 %; JENDL-5 Ru-96 at 200 MeV p -6.0 % (lin-lin), so that
   ! mt443 and the kkerma=2 limits were below the charged-particle
   ! heating of the acer production blocks. (DLA, IAEA, 2 Nov 2026)
   ebar=0
   dame=0
   dl=0
   hl=0
   ul=0
   nmu=nint(c(6))
   l=7+2*nint(c(5))
   do imu=1,nmu
      u=c(l+1)
      nr=nint(c(l+4))
      np=nint(c(l+5))
      iint=nint(c(l+7))
      next=l+6+2*nr+2*np
      ibase=l+5+2*nr
      h=0
      d=0
      do i=2,np
         xl=c(ibase+2*i-3)
         yl=c(ibase+2*i-2)
         xx=c(ibase+2*i-1)
         yy=c(ibase+2*i)
         if (xx.le.xl) cycle
         do ig7=1,ng8
            xg7=(xl+xx)/2+g8x(ig7)*(xx-xl)/2
            wg7=g8w(ig7)*(xx-xl)/2
            if (iint.eq.1) then
               fg7=yl
            else
               fg7=yl+(yy-yl)*(xg7-xl)/(xx-xl)
            endif
            if (irec.gt.0) then ! recoil energy
               eg7=(e-2*sqrt(e*awp*xg7)*u+awp*xg7)/(awrt+1-awp)
            else
               eg7=xg7
            endif
            h=h+wg7*fg7*eg7
            d=d+wg7*fg7*df(eg7,zp,ap,zt,at)
         enddo
      enddo
      l=next
      if (imu.gt.1) ebar=ebar+(u-ul)*(h+hl)/2
      if (imu.gt.1) dame=dame+(u-ul)*(d+dl)/2
      ul=u
      hl=h
      dl=d
   enddo
   return

   contains

      subroutine rec6cm
      !----------------------------------------------------------------
      ! Cm data: law 1 (lct=2, or lct=3 for a light
      ! particle) and law 6.  For each cm energy e' and cm cosine w
      ! of the emitted particle (mass awp):
      ! ilab6=0, recoil of the residual for the one-particle
      ! approximation (irec>0), mass amr=awrt+1-awp, lab energy
      !   er = amr/2*(vc**2+ur**2-2*vc*ur*w), ur=awp*sqrt(2e'/awp)/amr;
      ! ilab6=1, the emitted product itself (irec=0), lab energy
      !   er = awp/2*(vc**2+u**2+2*vc*u*w), u=sqrt(2e'/awp);
      ! vc=sqrt(2e)/(awrt+1) is the cm velocity.
      ! ebar=int int f(e',w) er dw de', dame=int int f(e',w) D(er) dw de'
      ! (f as returned by h6ddx, h6dis or h6psp, per unit e' and w).
      ! The e' intervals of the table are integrated with 8-point
      ! Gauss-Legendre, the cosine with the 64-point set of getsix.
      ! (DLA, IAEA, Oct 2026)
      !----------------------------------------------------------------
      integer::ndl,npl,ncl,ii,ig,isub,lx
      integer,parameter::nsub6=40
      real(kr)::amr,vc,x1,x2,epc,wep,dum1,dum2,w0,emx

      ebar=0
      dame=0
      amr=awrt+1-awp
      vc=sqrt(2*e)/(awrt+1)
      w0=0
      ! recoil generated from the only product given, the neutron, of
      ! a reaction that also emits charged particles: damage after
      ! their emission at every cm energy and cosine (dfk6)
      ! (DLA, IAEA, 24 Dec 2026)
      lk6=lcp6.and.ilab6.eq.0.and.law.eq.1.and.ncpk.gt.0.and.&
        nncp.eq.1.and.nint(zap).eq.1
      if (lk6) kcp6=1
      if (law.eq.6) then
         ! n-body phase space, isotropic in the cm system
         dum1=h6psp(zero,dum2,emx,w0,e,c)
         if (emx.le.zero) return
         do isub=1,nsub6
            x1=(isub-1)*emx/nsub6
            x2=isub*emx/nsub6
            do ig=1,ng8
               epc=x1+(x2-x1)*(1+g8x(ig))/2
               wep=(x2-x1)*g8w(ig)/2
               call mu6(epc,wep,3,0)
            enddo
         enddo
         return
      endif
      ! law 1: discrete lines (cm energies), then the continuum
      ndl=nint(c(3))
      npl=nint(c(6))
      if (npl.le.0) return
      ncl=nint(c(5))/npl
      if (ndl.gt.0) then
         dum1=h6dis(0,dum2,emx,w0,c,lang)
         do ii=1,ndl
            epc=abs(c(7+ncl*(ii-1)))
            call mu6(epc,one,2,ii)
         enddo
      endif
      if (npl.gt.ndl+1) then
         dum1=h6ddx(zero,dum2,emx,w0,c,lang,lep)
         do ii=ndl+1,npl-1
            lx=7+ncl*(ii-1)
            x1=c(lx)
            x2=c(lx+ncl)
            if (x2.le.x1) cycle
            do ig=1,ng8
               epc=x1+(x2-x1)*(1+g8x(ig))/2
               wep=(x2-x1)*g8w(ig)/2
               call mu6(epc,wep,1,0)
            enddo
         enddo
      endif
      return
      end subroutine rec6cm

      subroutine mu6(epc,wep,kind,id)
      !----------------------------------------------------------------
      ! Add wep times the integral over the cm cosine of
      ! f(epc,w)*er and f(epc,w)*D(er) to ebar and dame (see rec6cm).
      ! kind=1 continuum (h6ddx), 2 discrete line id (h6dis),
      ! 3 phase space (h6psp).
      ! (DLA, IAEA, Oct 2026)
      ! A Legendre expansion (lang=1) that becomes negative at some
      ! cosines is integrated with its sign: the integral over the
      ! cosine is then f0 and the mean lab energy, which depends on f0
      ! and f1 only, is the one of the file.  The original code set the
      ! negative values to zero without renormalizing: the integral was
      ! larger than f0 (ENDF/B-VIII.1 Zr-91 mt91 neutrons: +1.1% in
      ! energy at 19 MeV, mt301 -1.1%; Zr-93 the same; I-127 recoils +4
      ! to +11%).  Expansions without negative values: as before.
      ! (DLA, IAEA, 18 Dec 2026)
      ! The damage is that of the distribution without negative values
      ! that keeps f0, f1 and f2 (legpos in mathm, the rule of groupr
      ! and acer), not the signed integral.  Protection: if f1 does
      ! not belong to any distribution (e.g. |f1/f0|>1), the values set
      ! to zero and renormalized to f0 are used for both, with a
      ! message for the product.  (DLA, IAEA, 20 Dec 2026)
      !----------------------------------------------------------------
      integer::kind,id
      real(kr)::epc,wep
      integer::jq,nneg,i6,izp6,kmx,kept,lq
      real(kr)::amr,vc,ur,er,t,ww,dum1,dum2,pq(65)
      logical::liso
      real(kr)::ea,eb,dk,gk6(ng8)
      real(kr)::tq(nqn),es,ec,dc,tl(5),area
      character(60)::strn6
      amr=awrt+1-awp
      vc=sqrt(2*e)/(awrt+1)
      ur=awp*sqrt(2*epc/awp)/amr
      if (ilab6.eq.1) ur=sqrt(2*epc/awp)
      ! energy left after the neutron of cm energy epc and the nucleus
      ! that recoils from it: it does not depend on the cosine
      ! (DLA, IAEA, 24 Dec 2026)
      if (lk6) uk6=e*awrt/(awrt+1)+qcpk-epc*(awrt+1)/amr
      nneg=0
      ! continuum: h6ddx once for this secondary energy; it keeps the
      ! part that does not depend on the cosine and the values at the
      ! other cosines are formed here with the same expression (the
      ! legendre polynomials at the 64 cosines from a table made once).
      ! h6ddx was called for each of the 64 cosines, with a terp1 per
      ! coefficient and a legndr per call.  Results bit by bit those of
      ! before; speed only.  (DLA, IAEA, 24 Dec 2026)
      if (kind.eq.1.and..not.lplq6) then
         do jq=1,nq
            call legndr(qp(jq),pq,64)
            plq6(1:65,jq)=pq(1:65)
         enddo
         lplq6=.true.
      endif
      kcf6=3
      do jq=1,nq
         ww=qp(jq)
         if (kind.eq.1.and.jq.gt.1.and.kcf6.eq.0) then
            t=0
         else if (kind.eq.1.and.jq.gt.1.and.kcf6.eq.1) then
            t=0
            do lq=1,ncf6
               t=t+plq6(lq,jq)*(2*lq-1)*cf6(lq)/2
            enddo
         else if (kind.eq.1.and.jq.gt.1.and.kcf6.eq.2) then
            if (abs(acf6).gt.1.e-6_kr) then
               t=acf6*(cosh(acf6*ww)+rcf6*sinh(acf6*ww))/(2*sinh(acf6))
            else
               t=(1+rcf6*acf6*ww)/2
            endif
            t=t*scf6
            if (t.lt.zero) t=0
         else if (kind.eq.1) then
            lraw6=.true.
            lcf6=jq.eq.1
            t=h6ddx(epc,dum1,dum2,ww,c,lang,lep)
            lcf6=.false.
            lraw6=.false.
            ! isotropic at this secondary energy (every coefficient above
            ! the first zero): the lab energy is linear in the cosine,
            ! ea+eb*w.  Energy integral 2*ea; damage integral with the
            ! 8-point rule in the square root of the lab energy (dmu6)
            ! instead of the 64 cosines (DLA, IAEA, 24 Dec 2026)
            if (jq.eq.1.and.kcf6.eq.1) then
               liso=cf6(1).ge.zero
               do lq=2,ncf6
                  if (cf6(lq).ne.zero) liso=.false.
               enddo
               if (liso) then
                  if (cf6(1).eq.zero) return
                  if (ilab6.eq.1) then
                     ea=awp*(vc*vc+ur*ur)/2
                     eb=awp*vc*ur
                  else
                     ea=amr*(vc*vc+ur*ur)/2
                     eb=amr*vc*ur
                  endif
                  ebar=ebar+wep*cf6(1)*ea
                  if (lk6) then
                     ! the lab energy of the emitter is linear in the
                     ! cosine: 8-point rule (DLA, IAEA, 24 Dec 2026)
                     dk=0
                     do lq=1,ng8
                        dk=dk+g8w(lq)*cpkdam(ea+eb*g8x(lq),uk6)
                     enddo
                     dame=dame+wep*cf6(1)/2*dk
                  else
                     dame=dame+wep*cf6(1)/2*dmu6(ea,eb)
                  endif
                  return
               endif
            endif
         else if (kind.eq.2) then
            lraw6=.true.
            t=h6dis(id,dum1,dum2,ww,c,lang)
            lraw6=.false.
         else
            t=h6psp(epc,dum1,dum2,ww,e,c)
         endif
         tq(jq)=t
         if (t.lt.zero) nneg=nneg+1
      enddo
      if (nneg.eq.0) then
         ! no negative values: as before
         ! lk6: the damage after the charged particles is a smooth
         ! function of the cosine (the lab energy of the emitter is
         ! linear in it): computed at the 8 Gauss nodes of the module
         ! and interpolated to the cosines of the integration with the
         ! polynomial through the 8 values, instead of computed at each
         ! of them (16 values of the damage function each); same result
         ! within 1e-6 (DLA, IAEA, 25 Dec 2026)
         if (lk6) then
            if (.not.llg6) then
               do jq=1,nq
                  do lq=1,ng8
                     t=1
                     do i6=1,ng8
                        if (i6.ne.lq) t=t*(qp(jq)-g8x(i6))/(g8x(lq)-g8x(i6))
                     enddo
                     lg6(lq,jq)=t
                  enddo
               enddo
               llg6=.true.
            endif
            do lq=1,ng8
               gk6(lq)=cpkdam(amr*(vc*vc+ur*ur-2*vc*ur*g8x(lq))/2,uk6)
            enddo
         endif
         do jq=1,nq
            ww=qp(jq)
            t=tq(jq)
            if (t.le.zero) cycle
            if (ilab6.eq.1) then
               er=awp*(vc*vc+ur*ur+2*vc*ur*ww)/2
            else
               er=amr*(vc*vc+ur*ur-2*vc*ur*ww)/2
            endif
            ebar=ebar+wep*qw(jq)*t*er
            if (lk6) then
               dk=0
               do lq=1,ng8
                  dk=dk+lg6(lq,jq)*gk6(lq)
               enddo
               dame=dame+wep*qw(jq)*t*dk
            else
               dame=dame+wep*qw(jq)*t*df(er,zp,ap,zt,at)
            endif
         enddo
         return
      endif
      ! negative values: signed energy (es), energy and damage of the
      ! distribution without them (ec,dc) (DLA, IAEA, 20 Dec 2026)
      lraw6=.true.
      do jq=1,nqn
         ww=xqn(jq)
         if (kind.eq.1) tq(jq)=h6ddx(epc,dum1,dum2,ww,c,lang,lep)
         if (kind.eq.2) tq(jq)=h6dis(id,dum1,dum2,ww,c,lang)
      enddo
      lraw6=.false.
      kmx=nint(c(5))/nint(c(6))-2
      call legpos(nqn,xqn,wqn,tq,kmx,tl,kept,area)
      es=0
      ec=0
      dc=0
      do jq=1,nqn
         ww=xqn(jq)
         if (ilab6.eq.1) then
            er=awp*(vc*vc+ur*ur+2*vc*ur*ww)/2
         else
            er=amr*(vc*vc+ur*ur-2*vc*ur*ww)/2
         endif
         es=es+wqn(jq)*tq(jq)*er
         t=max(tq(jq),zero)
         if (kept.ge.0) t=legtlt(tq(jq),ww,tl)
         if (t.eq.zero) cycle
         ec=ec+wqn(jq)*t*er
         dc=dc+wqn(jq)*t*dfk6(er)
      enddo
      if (kept.ne.0) then
         if (es.gt.zero) ebar=ebar+wep*es
         dame=dame+wep*dc
         return
      endif
      ! protection
      ebar=ebar+wep*ec
      dame=dame+wep*dc
      izp6=nint(zap)
      do i6=1,nn6
         if (mtn6(i6).eq.mth.and.izn6(i6).eq.izp6) return
      enddo
      if (nn6.lt.nn6max) then
         nn6=nn6+1
         mtn6(nn6)=mth
         izn6(nn6)=izp6
      endif
      write(strn6,'(''mt'',i3,'' zap'',i6,'' e='',1p,e11.4,&
        &'' ep='',e11.4)') mth,izp6,e,epc
      call mess('getsix','legendre expansion without a possible&
        & mean cosine',strn6)
      call mess('getsix','values set to zero and renormalized used&
        & at those secondary energies',' ')
      return
      end subroutine mu6

      real(kr) function dfk6(er)
      !----------------------------------------------------------------
      ! Damage of the recoil of mu6 with lab energy er: the damage
      ! function of the nucleus, or (lk6) the damage after the emission
      ! of the charged particles which the evaluation does not describe
      ! (cpkdam with the energy left uk6).  (DLA, IAEA, 24 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::er
      if (lk6) then
         dfk6=cpkdam(er,uk6)
      else
         dfk6=df(er,zp,ap,zt,at)
      endif
      return
      end function dfk6

      real(kr) function dmu6(ea,eb)
      !----------------------------------------------------------------
      ! Integral over the cm cosine w (-1,1) of the damage D(x) of a
      ! product (charge zp, mass ap) whose lab energy is x=ea+eb*w:
      ! (1/eb) int D(x) dx from max(ea-eb,break) to ea+eb, with the
      ! 8-point Gauss-Legendre rule of the module in u=sqrt(x) (D(u*u)
      ! 2u is smooth from the displacement energy up), in panels of
      ! equal ratio where the range of u is wider than a factor rmx.
      ! Against a reference (2000 points per case, 1694 cases, 11
      ! product/lattice pairs, 0.2-200 MeV): 4e-10; the 64 cosines of
      ! mu6 are off by up to 5e-3 where the step of D at the
      ! displacement energy lies inside the range.
      ! (DLA, IAEA, 24 Dec 2026)
      !----------------------------------------------------------------
      real(kr)::ea,eb
      integer::kp,npn,ig
      real(kr)::x1,x2,u1,u2,ua,ub,u,sm
      real(kr),parameter::rmx=4
      integer,parameter::npmx=8
      dmu6=0
      if (zp.eq.zero) return
      x2=ea+eb
      if (x2.le.break.or.x2.le.zero) return
      if (eb.le.1.e-9_kr*ea) then
         dmu6=2*df(ea,zp,ap,zt,at)
         return
      endif
      x1=max(ea-eb,break,zero)
      u1=sqrt(x1)
      u2=sqrt(x2)
      npn=1
      if (u1.gt.zero) then
         if (u2.gt.rmx*u1) npn=min(npmx,int(log(u2/u1)/log(rmx))+1)
      else
         npn=4
      endif
      sm=0
      ua=u1
      do kp=1,npn
         if (kp.eq.npn) then
            ub=u2
         else if (u1.gt.zero) then
            ub=u1*(u2/u1)**(real(kp,kr)/npn)
         else
            ub=u2*kp/npn
         endif
         do ig=1,ng8
            u=(ua+ub)/2+(ub-ua)/2*g8x(ig)
            sm=sm+(ub-ua)/2*g8w(ig)*df(u*u,zp,ap,zt,at)*2*u
         enddo
         ua=ub
      enddo
      dmu6=sm/eb
      return
      end function dmu6

   end subroutine getsix

   subroutine h6cm(ep,epnext,term,nl,lang,lep,cnow)
   !-------------------------------------------------------------------
   ! Compute the Legendre coefficients for the double-differential
   ! cross section for secondary energy ep (in the lab system)
   ! using the ENDF-6 File 6 data in the cm system located
   ! in the array cnow.  Call with ep=0 to initialize.
   ! Thereafter, ep can be requested in any order.
   !-------------------------------------------------------------------
   use mathm ! provides legndr
   ! externals
   integer::nl,lang,lep
   real(kr)::ep,epnext,term(*),cnow(*)
   ! internals
   integer::i,na,l,j,ll,ndnow,npnow,ncnow
   real(kr)::aprime,epnn,epm,epn,w,t,epx,xx,cc,c,umin,dm
   real(kr)::umax,un,u,yy,test,epp,s,dx,ym,epnxt
   real(kr)::wlo,whi,f,eps,xc,elmax,e,epmax
   real(kr)::da
   integer,parameter::imax=10
   integer,parameter::mxlg=65
   real(kr)::p(mxlg)
   real(kr)::x(imax),y(imax,mxlg),yt(mxlg)
   real(kr),parameter::tol=0.02e0_kr
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::step=0.05e0_kr
   real(kr),parameter::check=.99999e0_kr
   real(kr),parameter::rdn=.999995e0_kr
   real(kr),parameter::rup=1.000005e0_kr
   real(kr),parameter::tiny=1.e-9_kr
   real(kr),parameter::dn=.999999e0_kr
   real(kr),parameter::up=1.000001e0_kr
   real(kr),parameter::thou=1.e-3_kr
   real(kr),parameter::amil=1.e-6_kr
   real(kr),parameter::one=1.e0_kr
   real(kr),parameter::onep5=1.5e0_kr
   real(kr),parameter::du=.0001e0_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   save na,eps,xc,ndnow,npnow,ncnow,elmax,e,epmax

   !--initialize.
   if (ep.gt.zero) go to 200
   e=cnow(2)
   ndnow=nint(cnow(3))
   npnow=nint(cnow(6))
   ncnow=nint(cnow(5))/npnow
   aprime=awp
   xc=aprime/(awrt+1)**2
   epnext=emax
   elmax=0
   epnn=emax
   epmax=0
   epm=0
   epn=0
   w=0
   if (npnow.ne.ndnow) then
      if (lang.gt.0) then
         t=h6ddx(ep,epn,epm,w,cnow,lang,lep)
      else
         t=h6psp(ep,epn,epm,w,e,cnow)
      endif
      if (epn.lt.epnn*(1-small)) epnn=epn
      if (epm.gt.epmax*(1+small)) epmax=epm
      elmax=e*(sqrt(epmax/e)+sqrt(xc))**2
      elmax=up*elmax
      epn=step*elmax
      if(epmax*up.lt.xc*e) epn=e*(sqrt(epmax/e)-sqrt(xc))**2
      if (epn.lt.epnext) epnext=epn
      eps=tiny/elmax
      epnext=dn*epnext
   endif
   if (ndnow.ne.0) then
      i=0
      t=h6dis(i,epn,epm,w,cnow,lang)
      do i=1,ndnow
         t=h6dis(i,epn,epm,w,cnow,lang)
         if (epn.lt.epnn*(1-small)) epnn=epn
         if (epn.gt.epmax*(1+small)) epmax=epn
         epx=dn*e*(sqrt(epn/e)-sqrt(xc))**2
         if (epx.lt.epnext*(1-small)) epnext=epx
         epx=up*e*(sqrt(epn/e)+sqrt(xc))**2
         if (epx.gt.elmax*(1+small)) elmax=epx
      enddo
   endif
   na=nl-1
   do l=1,nl
      term(l)=0
   enddo
   return

   !--normal entry.
  200 continue
   do l=1,nl
      term(l)=0
   enddo
   if (ndnow.eq.npnow) go to 330
   xx=ep/e
   cc=xc/xx
   c=sqrt(cc)
   umin=(1+cc-epmax/ep)/(2*c)
   if (umin.lt.check) go to 215
   if (c.le.one) go to 420
   if (c.gt.one) go to 320
  215 continue
   if (umin.lt.-one) umin=-one
   dm=(1-umin)/1000+amil
   if (dm.lt.thou/5) dm=thou/5
   epnn=emax

   !--for the continuum part of the distribution,
   !--integrate over the trajectory ep=constant
   !--using adaptive integration on lab cosine.
   umax=1
   un=umax
   x(2)=un
  220 continue
   if (x(2).le.umin) go to 310
   j=2
   do while (j.eq.2)
      u=un
      yy=1+cc-2*c*u
      test=amil
      if (yy.lt.test) then
         yy=amil
         c=u-thou
         cc=c*c
      endif
      epp=yy*ep
      w=(u-c)/sqrt(yy)
      if (lang.gt.0) then
         s=h6ddx(epp,epn,epm,w,cnow,lang,lep)
      else
         s=h6psp(epp,epn,epm,w,e,cnow)
      endif
      if (u.eq.umax.and.epn.lt.epnn) epnn=epn
      call legndr(u,p,na)
      j=1
      if (u.eq.umax) j=2
      x(j)=u
      do l=1,nl
         y(j,l)=p(l)*s/sqrt(yy)
      enddo
      un=u-(epn-epp)/(2*c*ep)
      if (un.gt.u-du) un=u-du
      if (un.lt.umin+du/10) un=umin
   enddo
   i=2
  240 continue
   if (i.eq.imax) go to 290
   dx=x(i)-x(i-1)
   if (dx.lt.dm) go to 290
   da=dx*(y(i,1)+y(i-1,1))/2
   if (da.lt.eps) go to 290
   u=(x(i-1)+x(i))/2
   yy=1+cc-2*c*u
   epp=yy*ep
   w=(u-c)/sqrt(yy)
   if (lang.gt.0) s=h6ddx(epp,epn,epm,w,cnow,lang,lep)
   if (lang.eq.0) s=h6psp(epp,epn,epm,w,e,cnow)
   call legndr(u,p,na)
   do l=1,nl
      yt(l)=p(l)*s/sqrt(yy)
   enddo
   do 250 l=1,nl
   ym=(y(i-1,l)+y(i,l))/2
   if (abs(yt(l)-ym).gt.l*tol*abs(ym)+eps) go to 260
  250 continue
   go to 290
   ! fails test
  260 continue
   i=i+1
   x(i)=x(i-1)
   do l=1,nl
      y(i,l)=y(i-1,l)
   enddo
   x(i-1)=u
   do l=1,nl
      y(i-1,l)=yt(l)
   enddo
   go to 240
   ! passes test
  290 continue
   do l=1,nl
      term(l)=term(l)+(x(i)-x(i-1))*(y(i,l)+y(i-1,l))/2
   enddo
   i=i-1
   if (i.gt.1) go to 240
   x(2)=x(1)
   do l=1,nl
      y(2,l)=y(1,l)
   enddo
   if (i.eq.1) go to 220
  310 continue
   epnxt=e*(sqrt(epnn/e)-sqrt(xc))**2
   if (epnxt.le.ep*(1+small)) epnxt=e*(sqrt(epnn/e)+sqrt(xc))**2
   if (epnxt.le.ep*(1+small)) epnxt=onep5*ep
   if (epnxt.gt.elmax*(1+small).and.elmax.gt.ep*(1+small))epnxt=elmax
   go to 400
  320 continue
   epnxt=(epnext+elmax)/2
   go to 400

   !--check for contributions from delta functions
  330 continue
   if (ndnow.eq.0) go to 400
   epnxt=emax
   do i=1,ndnow
      ll=7+ncnow*(i-1)
      epp=cnow(ll)
      w=(ep-epp-xc*e)/(2*sqrt(xc*e)*sqrt(epp))
      u=(xc*e+ep-epp)/(2*sqrt(xc*e)*sqrt(ep))
      wlo=-1
      whi=1
      if (w.ge.wlo.and.w.le.whi) then
         call legndr(u,p,na)
         f=h6dis(i,epn,epm,w,cnow,lang)
         f=f/(2*sqrt(xc*e*epp))
         epn=e*(sqrt(epp/e)+sqrt(xc))**2
         if (ep.lt.check*epn) then
            epn=rdn*epn
         else
            epn=rup*epn
         endif
         if (epn.lt.epnxt) epnxt=epn
         do l=1,nl
            term(l)=term(l)+f*p(l)
         enddo
      else if (w.lt.wlo) then
         epn=e*(sqrt(epp/e)-sqrt(xc))**2
         if (ep.lt.check*epn) then
            epn=rdn*epn
         else
            epn=rup*epn
         endif
         if (epn.lt.epnxt) epnxt=epn
      endif
   enddo

   !--select epnext
  400 continue
   epnext=epnxt
   return
  420 continue
   epnext=emax
   return
   end subroutine h6cm

   real(kr) function h6ddx(ep,epnext,epmax,w,cnow,lang,lep)
   !-------------------------------------------------------------------
   ! Retrieve the double differential cross section for
   ! secondary energy ep and cosine w (in the cm system) from a
   ! subsection in ENDF-6 File 6 format stored in cnow.  Call with
   ! ep=0 to initialize for each new e. Thereafter, ep can be
   ! requested in any order.  Only the continuum part is
   ! returned.  Delta functions, if given, must be handled
   ! separately.
   !-------------------------------------------------------------------
   use mathm ! provides legndr
   use util  ! provides error
   use endf  ! provides terp1
   ! externals
   integer::lang,lep
   real(kr)::ep,epnext,epmax,w,cnow(*)
   ! internals
   real(kr)::sb
   integer::ndnow,npnow,ncnow,mnow,inow,lnow,nl,na,l,lll
   integer::iza2,inn,ii,jj,ia,illdef
   real(kr)::enow,efirst,eplast,t,tt,s,r,aa,tii,tjj
   real(kr)::x1,x2,y1,y2
   integer,parameter::nlmax=65
   real(kr)::p(nlmax)
   real(kr),parameter::up=1.00001e0_kr
   real(kr),parameter::dn=.99999e0_kr
   real(kr),parameter::off=.999995e0_kr
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   save efirst,enow,nl,inow,mnow,lnow,ncnow,na,illdef

   !--initialize
   if (ep.eq.zero) then
      enow=cnow(2)
      ndnow=nint(cnow(3))
      npnow=nint(cnow(6))
      ncnow=nint(cnow(5))/npnow
      mnow=7+(npnow-1)*ncnow
      inow=7+ncnow*ndnow
      lnow=inow
      if (cnow(lnow).le.zero) lnow=lnow+ncnow
      epnext=cnow(lnow)
      epmax=cnow(mnow)
      nl=ncnow-1
      if (nl.gt.nlmax) call error('h6ddx',&
        'too many legendre terms',' ')
      na=nl-1
      efirst=0
      h6ddx=0
      illdef=0
      return
   endif

   !--check for desired interpolation range
   if (ep.lt.efirst*(1-small)) go to 200
   if (ep.gt.cnow(mnow)) go to 190
  130 continue
   epnext=cnow(lnow)
   if (ep.lt.off*epnext) go to 140
   if (lnow.ge.mnow) go to 135
   lnow=lnow+ncnow
   go to 130
  135 continue
   go to 150
  140 continue
   if (lnow.le.ncnow) go to 200
   eplast=cnow(lnow-ncnow)
   if (ep.ge.off*eplast) go to 150
   if (lnow.le.inow+ncnow) go to 150
   lnow=lnow-ncnow
   go to 130
  150 continue
   go to 210

   !--return zero above table
  190 continue
   t=0
   epnext=emax
   if (lcf6) kcf6=0
   go to 350

   !--use analytic form below efirst.
  200 continue
   t=0
   if (lcf6) kcf6=0
   go to 350

   !--legendre coefficients
  210 continue
   if (lang.eq.1) then
      call legndr(w,p,na)
      t=0
      do l=1,nl
         tt=0
         if (l.le.ncnow-1&
             .and.ep.ge.cnow(inow)*(1-small)&
             .and.ep.le.cnow(mnow)*(1+small)) then
            lll=lnow+l
            x1=cnow(lnow-ncnow)
            x2=cnow(lnow)
            if (x1.eq.x2.and.lep.gt.1) then
               x2=sigfig(x2,6,1)
               if (illdef.eq.0) then
                  illdef=1
               endif
            endif
            y1=cnow(lll-ncnow)
            y2=cnow(lll)
            call terp1(x1,y1,x2,y2,ep,tt,lep)
         endif
         if (lcf6) cf6(l)=tt
         t=t+p(l)*(2*l-1)*tt/2
      enddo
      if (lcf6) then
         kcf6=1
         ncf6=nl
      endif
      ! negative values kept when asked for (DLA, IAEA, 18 Dec 2026)
      if (t.lt.zero.and..not.lraw6) t=0

   !--kalbach systematics
   else if (lang.eq.2) then
      s=0
      r=0
      if (ep.ge.cnow(inow)*(1-small).and.&
          ep.le.cnow(mnow)*(1+small)) then
         x1=cnow(lnow-ncnow)
         x2=cnow(lnow)
         if (x1.eq.x2.and.lep.gt.1) then
            x2=sigfig(x2,6,1)
            if (illdef.eq.0) then
               illdef=1
            endif
         endif
         y1=cnow(lnow-ncnow+1)
         y2=cnow(lnow+1)
         call terp1(x1,y1,x2,y2,ep,s,lep)
         y1=cnow(lnow-ncnow+2)
         y2=cnow(lnow+2)
         call terp1(x1,y1,x2,y2,ep,r,lep)
      endif
      iza2=nint(zap)
      ! the incident particle is a neutron (izap is the product or the
      ! residual here; NJOY2016.80 used it as the projectile)
      ! (DLA, IAEA, 5 Oct 2026)
      if (na.ge.2) then
         ! slope a given in the file (NA=2, ENDF-102 6.2.3.2), interpolated
         ! with the law of r; it was always computed (DLA, IAEA, 22 Dec 2026)
         aa=0
         if (ep.ge.cnow(inow)*(1-small).and.&
             ep.le.cnow(mnow)*(1+small))&
           call terp1(x1,cnow(lnow-ncnow+3),x2,cnow(lnow+3),ep,aa,lep)
      else
         aa=bacha(1,iza2,izat,enow,ep)
      endif
      if (lcf6) then
         kcf6=2
         scf6=s
         rcf6=r
         acf6=aa
      endif
      ! limit a -> 0 (isotropic plus r a mu) (DLA, IAEA, 22 Dec 2026)
      if (abs(aa).gt.1.e-6_kr) then
         t=aa*(cosh(aa*w)+r*sinh(aa*w))/(2*sinh(aa))
      else
         t=(1+r*aa*w)/2
      endif
      t=t*s
      if (t.lt.zero) t=0

   !--tabulated angular distribution
   else if (lang.ge.11.and.lang.le.15) then
      inn=lang-10
      ii=lnow-ncnow
      jj=lnow
      x1=cnow(ii)
      x2=cnow(jj)
      if (x1.eq.x2.and.lep.gt.1) then
         x2=sigfig(x2,6,1)
         if (illdef.eq.0) then
            illdef=1
         endif
      endif
      y1=cnow(ii+1)
      y2=cnow(jj+1)
      call terp1(x1,y1,x2,y2,ep,s,lep)
      tii=0
      do ia=1,na,2
         if (w.ge.cnow(ii+1+ia).and.w.le.cnow(ii+3+ia)) then
            call terp1(cnow(ii+1+ia),cnow(ii+2+ia),cnow(ii+3+ia),&
              cnow(ii+4+ia),w,tii,inn)
         endif
      enddo
      tjj=0
      do ia=1,na,2
         if (w.ge.cnow(jj+1+ia).and.w.le.cnow(jj+3+ia)) then
            call terp1(cnow(jj+1+ia),cnow(jj+2+ia),cnow(jj+3+ia),&
              cnow(jj+4+ia),w,tjj,inn)
         endif
      enddo
      ! f(mu) of each row = b0 b(mu) / (integral of b over mu), then
      ! interpolated between the rows, as the absolute coefficients of
      ! lang=1.  ENDF-102 6.2.3.3 stores b(mu) = 0.5 f(mu)/f0 (integral
      ! 0.5), the LAW=7 conversion of acer f(mu)/f0 (integral 1): the
      ! integral removes the convention.  b0 interpolated times the
      ! interpolated shape lost a third of the continuum next to a row
      ! with b0 = 0; b0 was extrapolated outside the continuum and
      ! negative values were kept (DLA, IAEA, 20 Dec 2026)
      sb=tabmu(cnow(ii+2),na/2,inn)
      if (sb.gt.zero) then
         tii=cnow(ii+1)*tii/sb
      else
         tii=0
      endif
      sb=tabmu(cnow(jj+2),na/2,inn)
      if (sb.gt.zero) then
         tjj=cnow(jj+1)*tjj/sb
      else
         tjj=0
      endif
      call terp1(x1,tii,x2,tjj,ep,t,lep)
      if (ep.lt.cnow(inow)*(1-small).or.&
        ep.gt.cnow(mnow)*(1+small)) t=0
      if (t.lt.zero) t=0

   !--bad value for lang
   else
      call error('h6ddx','illegal lang.',' ')
   endif

   !--return final value
  350 continue
   h6ddx=t
   if (lep.gt.1) return
   if (epnext.eq.emax) return
   if (ep.lt.dn*dn*epnext) then
      epnext=dn*epnext
   else
      epnext=up*epnext
   endif
   return
   end function h6ddx

   real(kr) function h6dis(i,epnext,epmax,w,cnow,lang)
   !-------------------------------------------------------------------
   ! retrieve the double differential cross section for
   ! discrete-energy i and cosine w (in the cm system) from a
   ! subsection in endf-6 file 6 format stored in cnow.  call with
   ! i=0 to initialize for each new e. thereafter, i can be
   ! requested in any order.
   !-------------------------------------------------------------------
   use util  ! provides error
   use mathm ! provides legndr
   use endf  ! provides terp1
   ! externals
   integer::i,lang
   real(kr)::epnext,epmax,w,cnow(*)
   ! internals
   real(kr)::sb
   integer::ndnow,npnow,ncnow,inow,lnow,mnow,nl,na,l,iza2,inn,ia
   integer,parameter::mxlg=65
   real(kr)::enow,t,s,r,aa
   real(kr)::p(mxlg)
   real(kr),parameter::zero=0
   save nl,inow,lnow,mnow,ncnow,na,enow

   !--initialize
   if (i.eq.0) then
      enow=cnow(2)
      ndnow=nint(cnow(3))
      npnow=nint(cnow(6))
      ncnow=nint(cnow(5))/npnow
      inow=7
      lnow=inow
      mnow=lnow+(ndnow-1)*ncnow
      epnext=cnow(lnow)
      epmax=cnow(mnow)
      nl=ncnow-1
      na=nl-1
      h6dis=0
      return
   endif

   !--select desired discrete line
   inow=7+(i-1)*ncnow
   epnext=cnow(inow)
   t=0.

   !--legendre coefficients
   if (lang.eq.1) then
      call legndr(w,p,na)
      t=0
      ! the row of a line is E', b0, b1, ... bNA with b0 the probability
      ! of the line: the sum took b(l) for P(l-1), the E' of the next row
      ! for the last term, and multiplied by b0 again (as groupr f6dis)
      ! (DLA, IAEA, 20 Dec 2026)
      do l=1,nl
         if (l.le.ncnow-1) then
            t=t+(2*l-1)*p(l)*cnow(inow+l)/2
         endif
      enddo
      ! negative values kept when asked for (DLA, IAEA, 18 Dec 2026)
      if (t.lt.zero.and..not.lraw6) t=0

   !--kalbach systematics
   else if (lang.eq.2) then
      s=cnow(inow+1)
      r=cnow(inow+2)
      iza2=nint(zap)
      ! the incident particle is a neutron (see h6ddx)
      ! (DLA, IAEA, 5 Oct 2026)
      ! slope a given in the file (NA=2) (DLA, IAEA, 22 Dec 2026)
      if (na.ge.2) then
         aa=cnow(inow+3)
      else
         aa=bacha(1,iza2,izat,enow,epnext)
      endif
      if (abs(aa).gt.1.e-6_kr) then
         t=aa*(cosh(aa*w)+r*sinh(aa*w))/(2*sinh(aa))
      else
         t=(1+r*aa*w)/2
      endif
      t=t*s
      if (t.lt.zero) t=0

   !--tabulated angular distribution
   else if (lang.ge.11.and.lang.le.15) then
      inn=lang-10
      t=0
      do ia=1,na-2,2
         if (w.ge.cnow(inow+1+ia).and.w.le.cnow(inow+3+ia)) then
            call terp1(cnow(inow+1+ia),cnow(inow+2+ia),&
              cnow(inow+3+ia),cnow(inow+4+ia),w,t,inn)
         endif
      enddo
      ! f(mu) = b0 b(mu) / (integral of b over mu): ENDF-102 6.2.3.3
      ! stores b(mu) = 0.5 f(mu)/f0 (integral 0.5), the LAW=7 conversion
      ! of acer f(mu)/f0 (integral 1); the integral of the row removes the
      ! convention (DLA, IAEA, 20 Dec 2026)
      sb=tabmu(cnow(inow+2),na/2,inn)
      if (sb.gt.zero) then
         t=t*cnow(inow+1)/sb
      else
         t=0
      endif

   !--illegal lang
   else
      call error('h6dis','illegal lang.',' ')
   endif

   !--return final value
   h6dis=t
   return
   end function h6dis

   real(kr) function bacha(iza1i,iza2,izat,e,ep)
   !-------------------------------------------------------------------
   ! Compute the Kalbach a parameter.
   !-------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::iza1i,iza2,izat
   real(kr)::e,ep
   ! internals
   integer::iza1,iza
   real(kr)::aa,za,ac,zc,ab,zb,nc,nb,na,sa,sb
   real(kr)::ecm,ea,eb,x1,x3,fa,fb
   integer,save::iza1s=-1,iza2s=-1,izats=-1
   real(kr),save::sas,sbs,aas,acs,abs6
   real(kr),save::esv=-1,epsv=-1,bsv=0
   character(60)::strng
   real(kr),parameter::third=.333333333e0_kr
   real(kr),parameter::twoth=.666666667e0_kr
   real(kr),parameter::fourth=1.33333333e0_kr
   real(kr),parameter::c1=15.68e0_kr
   real(kr),parameter::c2=-28.07e0_kr
   real(kr),parameter::c3=-18.56e0_kr
   real(kr),parameter::c4=33.22e0_kr
   real(kr),parameter::c5=-0.717e0_kr
   real(kr),parameter::c6=1.211e0_kr
   real(kr),parameter::s2=2.22e0_kr
   real(kr),parameter::s3=8.48e0_kr
   real(kr),parameter::s4=7.72e0_kr
   real(kr),parameter::s5=28.3e0_kr
   real(kr),parameter::brk1=130.e0_kr
   real(kr),parameter::brk2=41.e0_kr
   real(kr),parameter::half=0.5e0_kr
   real(kr),parameter::b1=0.04e0_kr
   real(kr),parameter::b2=1.8e-6_kr
   real(kr),parameter::b3=6.7e-7_kr
   real(kr),parameter::tomev=1.e-6_kr
   real(kr),parameter::zero=0

   iza1=iza1i
   if (iza1i.eq.0) iza1=1
   if (iza1.eq.iza1s.and.iza2.eq.iza2s.and.izat.eq.izats.and.&
     e.eq.esv.and.ep.eq.epsv) then
      bacha=bsv
      return
   endif
   ! separation energies kept for the same projectile, product and
   ! target (DLA, IAEA, 19 Dec 2026)
   if (iza1.ne.iza1s.or.iza2.ne.iza2s.or.izat.ne.izats) then
   iza=izat
   if (iza.eq.6000) iza=6012
   if (iza.eq.12000) iza=12024
   if (iza.eq.14000) iza=14028
   if (iza.eq.16000) iza=16032
   if (iza.eq.17000) iza=17035
   if (iza.eq.19000) iza=19039
   if (iza.eq.20000) iza=20040
   if (iza.eq.22000) iza=22048
   if (iza.eq.23000) iza=23051
   if (iza.eq.24000) iza=24052
   if (iza.eq.26000) iza=26056
   if (iza.eq.28000) iza=28058
   if (iza.eq.29000) iza=29063
   if (iza.eq.31000) iza=31069
   if (iza.eq.40000) iza=40090
   if (iza.eq.42000) iza=42096
   if (iza.eq.48000) iza=48112
   if (iza.eq.49000) iza=49115
   if (iza.eq.50000) iza=50120
   if (iza.eq.63000) iza=63151
   if (iza.eq.72000) iza=72178
   if (iza.eq.74000) iza=74184
   if (iza.eq.82000) iza=82208
   aa=mod(iza,1000)
   if (aa.eq.zero) then
      write(strng,'(''dominant isotope not known for '',i8)') iza
      call error('bacha',strng,' ')
   endif
   za=int(iza/1000)
   ac=aa+mod(iza1,1000)
   zc=za+int(iza1/1000)
   ab=ac-mod(iza2,1000)
   zb=zc-int(iza2/1000)
   na=nint(aa-za)
   nb=nint(ab-zb)
   nc=nint(ac-zc)
   sa=c1*(ac-aa)&
     +c2*((nc-zc)**2/ac-(na-za)**2/aa)&
     +c3*(ac**twoth-aa**twoth)&
     +c4*((nc-zc)**2/ac**fourth-(na-za)**2/aa**fourth)&
     +c5*(zc**2/ac**third-za**2/aa**third)&
     +c6*(zc**2/ac-za**2/aa)
   if (iza1.eq.1002) sa=sa-s2
   if (iza1.eq.1003) sa=sa-s3
   if (iza1.eq.2003) sa=sa-s4
   if (iza1.eq.2004) sa=sa-s5
   sb=c1*(ac-ab)&
     +c2*((nc-zc)**2/ac-(nb-zb)**2/ab)&
     +c3*(ac**twoth-ab**twoth)&
     +c4*((nc-zc)**2/ac**fourth-(nb-zb)**2/ab**fourth)&
     +c5*(zc**2/ac**third-zb**2/ab**third)&
     +c6*(zc**2/ac-zb**2/ab)
   if (iza2.eq.1002) sb=sb-s2
   if (iza2.eq.1003) sb=sb-s3
   if (iza2.eq.2003) sb=sb-s4
   if (iza2.eq.2004) sb=sb-s5
   iza1s=iza1
   iza2s=iza2
   izats=izat
   sas=sa
   sbs=sb
   aas=aa
   acs=ac
   abs6=ab
   endif
   sa=sas
   sb=sbs
   aa=aas
   ac=acs
   ab=abs6
   ecm=aa*e/ac
   ea=ecm*tomev+sa
   eb=tomev*ep*ac/ab+sb
   x1=eb
   if (ea.gt.brk1) x1=brk1*eb/ea
   x3=eb
   if (ea.gt.brk2) x3=brk2*eb/ea
   fa=1
   if (iza1.eq.2004) fa=0
   fb=1
   if (iza2.eq.1) fb=half
   if (iza2.eq.2004) fb=2
   bacha=b1*x1+b2*x1**3+b3*fa*fb*x3**4
   esv=e
   epsv=ep
   bsv=bacha
   return
   end function bacha

   real(kr) function h6psp(ep,epnext,epmax,w,e,c)
   !-------------------------------------------------------------------
   ! Compute the double differential cross section for this incident
   ! energy (in the lab system), and secondary energy ep and cosine
   ! w (in the CM system) using the n-body phase-space formula.
   ! Call with ep=0 to initialize the retrieval routine for each
   ! new e.  Thereafter, ep can be requested in any order.
   !-------------------------------------------------------------------
   use endf ! provides contio
   use util ! provides error
   ! externals
   real(kr)::ep,epnext,epmax,w,e,c(*)
   ! internals
   integer::npsx
   real(kr)::apsx,f1,f2,test,s,cn,ex,eimax
   real(kr),parameter::c3=1.2732e0_kr
   real(kr),parameter::c4=3.2813e0_kr
   real(kr),parameter::c5=5.8205e0_kr
   real(kr),parameter::thrhaf=1.5e0_kr
   real(kr),parameter::sevhaf=3.5e0_kr
   real(kr),parameter::step=0.05e0_kr
   real(kr),parameter::rndup=1.000001e0_kr
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   save cn,ex,eimax

   !--initialize
   if (ep.eq.zero) then
      apsx=c(1)
      npsx=nint(c(6))
      f1=(apsx-awp)/apsx
      f2=awrt/(awrt+1)
      ex=thrhaf*npsx-4
      eimax=f1*(f2*e+q)
      if (eimax.le.zero) eimax=1
      if (npsx.eq.3) then
         cn=c3/eimax**2
      else if (npsx.eq.4) then
         cn=c4/eimax**sevhaf
      else if (npsx.eq.5) then
         cn=c5/eimax**5
      else
         call error('h6psp','3, 4, or 5 particles only.',' ')
      endif
      h6psp=0
      epnext=step*eimax
      test=1
      if (eimax.eq.test) epnext=emax
      epmax=eimax
      return
   endif

   !--compute cross section
   s=0
   if (ep.lt.eimax*(1-small)) s=cn*sqrt(ep)*(eimax-ep)**ex
   h6psp=s
   epnext=ep+step*eimax
   if (epnext.gt.eimax*(1+small)) epnext=rndup*eimax
   if (ep.ge.eimax*(1-small)) epnext=emax
   return
   end function h6psp

   subroutine tabsq6(g,h,a,law,lep,z,awr,e,yld)
   !-------------------------------------------------------------------
   ! Compute average of photon recoil energy from capture and
   ! corresponding damage energy for File 6 capture photons
   ! The continuum is integrated with the half width of each interval
   ! (the Gauss weights add to 2): it had twice its weight against
   ! the discrete photons.  LEP=1 spectra are histograms, they were
   ! taken lin-lin (DLA, IAEA, 17 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::law,lep
   real(kr)::g,h,a(*),z,awr,e,yld(*)
   ! internals
   integer::nd,np,ncyc,ibase,inn,nc,i,j,ip,ir,idis,k
   real(kr)::ein,rein,x,y,xr,awc,xh,yh,xl,yl,dx,s,yield,enext,xa,xb,xc

   !--initialize
   ein=2*tm
   rein=1/ein
   g=0
   h=0
   s=0
   nd=nint(a(3))
   np=nint(a(6))
   ncyc=nint(a(5))/np
   ibase=6
   inn=2
   if (lep.eq.1) inn=1

   !--interpolate the photon yield
   ip=2
   ir=1
   call terpa(yield,e,enext,idis,yld(1),ip,ir)
   ! above the last energy of the yield table (increasing energies)
   ! the last yield, as sixbar uses it (DLA, IAEA, 23 Dec 2026)
   ip=7+2*nint(yld(5))
   ir=ip+2*nint(yld(6))-2
   if (yld(ir).ge.yld(ip).and.e.gt.yld(ir)*(1+1.e-5_kr).and.&
     yld(ir+1).ne.0) yield=yld(ir+1)

   !--accumulate contributions from discrete levels
   if (nd.ne.0) then
      do i=1,nd
         x=a(ibase+ncyc*(i-1)+1)
         ! primary photons (e'<0) (DLA, IAEA, 18 Dec 2026)
         if (x.lt.0.e0_kr) then
            x=-x
            if (lpsh6) x=x+e*awr/(awr+1)
         endif
         y=a(ibase+ncyc*(i-1)+2)
         xr=x*x*rein
         g=g+xr*y
         awc=awr+1
         h=h+df(xr,z,awc,z,awr)*y
         s=s+y
      enddo
   endif

   !--accumulate contributions from continuum
   if (np.gt.nd) then
      nc=np-nd
      ibase=ibase+ncyc*nd
      xh=a(ibase+1)
      yh=a(ibase+2)
      do i=2,nc
         xl=xh
         xh=a(ibase+ncyc*(i-1)+1)
         yl=yh
         yh=a(ibase+ncyc*(i-1)+2)
         if (xl.ne.xh) then
            ! the interval is divided at the photon energy whose recoil
            ! energy is the displacement threshold, where the damage
            ! function has a step (no rule converges across it)
            ! (DLA, IAEA, 18 Dec 2026)
            xb=sqrt(break*ein)
            do k=1,2
               xa=xl
               xc=xh
               if (xb.gt.xl.and.xb.lt.xh) then
                  if (k.eq.1) xc=xb
                  if (k.eq.2) xa=xb
               else if (k.eq.2) then
                  exit
               endif
               dx=(xc-xa)/2
               do j=1,ng8
                  x=xa+(1+g8x(j))*dx
                  call terp1(xl,yl,xh,yh,x,y,inn)
                  xr=x*x*rein
                  g=g+g8w(j)*xr*dx*y
                  h=h+g8w(j)*df(xr,z,awr+1,z,awr)*dx*y
                  s=s+g8w(j)*dx*y
               enddo
            enddo
         endif
      enddo
   endif

   !--finished
   g=yield*g/s
   h=yield*h/s
   return
   end subroutine tabsq6

   subroutine hgtfle(e,enext,idis,fle,nle,lcd,matd,mfd,mtd,nin,c,nc)
   !-------------------------------------------------------------------
   ! Retrieve or compute Legendre coefficients at e.
   ! Return isotropic distribution below first point.
   !-------------------------------------------------------------------
   use util ! provides error,mess
   use endf ! provides endf routines
   use mathm ! provides legfit
   ! externals
   integer::idis,nle,lcd,matd,mfd,mtd,nin,nc
   real(kr)::e,enext,fle(*),c(nc)
   ! internals
   integer::nb,iso,lvt,ltt,ltt3,lttn,nwc,i,nlmax,il,l
   integer::iraw,ir,nne,ne,inn,innt,lct,nlo,nhi
   real(kr)::test,awr,elo,ehi,fnrm
   integer::lnrm,lnul
   character(60)::strng
   real(kr)::flo(65),fhi(65)
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::zero=0
   save iso,iraw,ir,nne,ne,inn
   save elo,ehi,nlo,nhi,flo,fhi,ltt,ltt3,lttn
   save lct,awr,lnrm,lnul
   ! tables with negative values (DLA, IAEA, 20 Dec 2026)
   integer::kept
   real(kr)::tl(5),area
   logical::neglo,neghi
   save neglo,neghi

   !--initialize
   idis=0
   lnegfl=.false.
   if (e.gt.zero) go to 110
   iso=0
   neglo=.false.
   neghi=.false.
   lnrm=0
   lnul=0
   call findf(matd,mfd,mtd,nin)
   call contio(nin,0,0,c,nb,nwc)
   awr=c(2)
   lvt=nint(c(3))
   ltt=nint(c(4))
   ltt3=ltt
   if (ltt.eq.3) then
      ltt=1
      lttn=1
   endif
   if (lvt.eq.0) then
      call contio(nin,0,0,c,nb,nwc)
   else
      call listio(nin,0,0,c,nb,nwc)
      do while (nb.ne.0)
         call moreio(nin,0,0,c(7),nb,nwc)
      enddo
   endif
   iso=nint(c(3))
   lct=nint(c(4))
   ! check for lab distribution for two-body scattering.
   test=10
   if (lct.eq.1.and.awr.ge.test) then
      if (mtd.ge.51.and.mtd.le.90) then
         write(strng,&
           '(''lab distribution changed to cm for mt '',i3)') mtd
         call mess('hgtfle',strng,' ')
         lct=2
      endif
   endif
   if (iso.ne.1) then
      call tab2io(nin,0,0,c(1),nb,nwc)
      ne=nint(c(6))
      ! read in raw data at first incident energy point
      ! retrieve or compute legendre coefficients.
      iraw=1+nwc
      if (ltt.eq.1) call listio(nin,0,0,c(iraw),nb,nwc)
      if (ltt.eq.2) call tab1io(nin,0,0,c(iraw),nb,nwc)
      if (nb.ne.0) then
         l=iraw
         do while (nb.ne.0)
           l=l+nwc
           call moreio(nin,0,0,c(l),nb,nwc)
         enddo
      endif
      elo=c(iraw+1)
      nlo=nle
      call hgetco(flo,nlo,lcd,c(iraw),lct,ltt,awr,idis,fnrm)
      ! zero table: isotropic moments (fl(1)=1, others 0) (DLA, IAEA, 21 Oct 2026)
      if (ltt.eq.2.and.fnrm.le.zero) then
         call hnull(lnul,mfd,mtd,elo)
      else
         call hnorm(fnrm,lnrm,mfd,mtd,c(iraw+1))
      endif
      if (ltt.eq.1) call listio(nin,0,0,c(iraw),nb,nwc)
      if (ltt.eq.2) call tab1io(nin,0,0,c(iraw),nb,nwc)
      if (nb.ne.0) then
         l=iraw
         do while (nb.ne.0)
           l=l+nwc
           call moreio(nin,0,0,c(l),nb,nwc)
         enddo
      endif
      ehi=c(iraw+1)
      nhi=nle
      call hgetco(fhi,nhi,lcd,c(iraw),lct,ltt,awr,idis,fnrm)
      ! zero table: the low table is kept (DLA, IAEA, 21 Oct 2026)
      if (ltt.eq.2.and.fnrm.le.zero) then
         call hnull(lnul,mfd,mtd,ehi)
         do i=1,nlo
            fhi(i)=flo(i)
         enddo
         nhi=nlo
      else
         call hnorm(fnrm,lnrm,mfd,mtd,c(iraw+1))
      endif
      call legfit(flo,nlo,tl,kept,area)
      neglo=kept.ge.0
      call legfit(fhi,nhi,tl,kept,area)
      neghi=kept.ge.0
      ! check for total isotropy.
      if (ne.eq.2.and.nlo.eq.1.and.nhi.eq.1) iso=1
   endif
   if (iso.eq.1) then
      nle=1
      enext=etop
   else
      enext=elo
   endif
   nne=2
   ir=1
   inn=nint(c(6+2*ir))
   return

   !--normal entry
   !--is desired energy in current panel
  110 continue
   if (nle.eq.1) go to 150
   if (iso.eq.1) go to 150
   if (e.lt.ehi*(1-small)) go to 130
   ! ltt=3, node of the tape equal to the switch energy.  The tables
   ! are used from the switch energy (below), which is right where the
   ! evaluation has a repeated energy there: reconr leaves the lower
   ! side just below it and the upper side at it.  Where the evaluation
   ! gives the step with two energies a few units of the last digit
   ! apart (FENDL-3.2d O-16 at 30 MeV: 3.0e7 and 3.000001e7) the node
   ! at the switch energy carries the cross sections of the LOWER side:
   ! it takes the Legendre coefficients (it took the tables: 17 % more
   ! elastic heating at that node, and with tolgr=0 a ramp to it from
   ! the node before) (DLA, IAEA, 24 Dec 2026)
   if (nne.eq.ne.and.ltt3.eq.3.and.lttn.eq.1.and.&
     e.le.ehi*(1+small)) then
      if (lowsid(e)) then
         write(strng,'(''mt'',i3,'': legendre side at the switch '',&
           &''energy'',1p,e12.5,'' ev'')') mtd,e
         call mess('hgtfle',strng,'node of the tape = lower side of a step')
         go to 130
      endif
   endif
   ! the 1 % above the last energy is for the end of the data.  With
   ! ltt=3 it also acted at the last energy of the Legendre part:
   ! the coefficients were extrapolated up to 1.01 times the switch
   ! energy and the tables started there with a step (FENDL-3.2d
   ! C-12: elastic heating +30 % from 20 to 20.2 MeV; inherited from
   ! LANL).  At the switch energy and above the tables are used.
   ! (DLA, IAEA, 23 Dec 2026)
   if (nne.eq.ne.and.e.lt.ehi+ehi/100.and.&
     .not.(ltt3.eq.3.and.lttn.eq.1)) go to 130

   !--no.  slide raw high energy data into low energy positions.
  120 continue
   do i=1,nhi
      flo(i)=fhi(i)
   enddo
   nlo=nhi
   elo=ehi
   neglo=neghi

   !--read in new raw data at high energy.
   if (nne.eq.ne.and.ltt3.eq.3.and.lttn.eq.1) then
      call tab2io(nin,0,0,c(1),nb,nwc)
      ne=nint(c(6))
      nne=0
      ir=1
      ltt=2
      lttn=2
   else if (nne.eq.ne) then
      call error('hgtfle','desired energy above highest given.',' ')
   endif
  121 continue
   if (ltt.eq.1) call listio(nin,0,0,c(iraw),nb,nwc)
   if (ltt.eq.2) call tab1io(nin,0,0,c(iraw),nb,nwc)
   if (nb.ne.0) then
      l=iraw
      do while (nb.ne.0)
        l=l+nwc
        call moreio(nin,0,0,c(l),nb,nwc)
      enddo
   endif
   ehi=c(iraw+1)
   nhi=nle
   call hgetco(fhi,nhi,lcd,c(iraw),lct,ltt,awr,idis,fnrm)
   nne=nne+1
   if (nne.gt.nint(c(5+2*ir))) ir=ir+1
   inn=nint(c(6+2*ir))
   ! table with zero integral (no distribution in the data): skipped,
   ! the neighbouring tables are interpolated; above the last valid
   ! table that one is kept (as ACER, which omits the table from the
   ! ACE grid) (DLA, IAEA, 21 Oct 2026)
   if (ltt.eq.2.and.fnrm.le.zero) then
      call hnull(lnul,mfd,mtd,ehi)
      if (nne.lt.ne) go to 121
      do i=1,nlo
         fhi(i)=flo(i)
      enddo
      nhi=nlo
   else
      call hnorm(fnrm,lnrm,mfd,mtd,c(iraw+1))
   endif
   call legfit(fhi,nhi,tl,kept,area)
   neghi=kept.ge.0
   ! an energy that is above the last energy of the Legendre part of
   ! an ltt=3 section when that energy is read here (the grid went
   ! over its last interval in one step): the tables follow; the code
   ! stopped and extrapolated the coefficients for that energy (seen
   ! with the short grid of hpas2: FENDL-3.2d C-12 elastic heating
   ! +25 % at 22 MeV; inherited from LANL) (DLA, IAEA, 23 Dec 2026)
   if (ehi.le.e*(1+small).and.(nne.lt.ne.or.&
     (ltt3.eq.3.and.lttn.eq.1))) go to 120

   !--yes.  interpolate for coefficients at desired energy.
  130 continue
   if (e.lt.elo*(1-small)) go to 140
   nlmax=nlo
   if (nlmax.lt.nhi) nlmax=nhi
   do i=1,nle
      if (i.le.nlmax) then
         innt=inn
         if (innt.eq.4.or.innt.eq.5) then
            if (flo(i)*fhi(i).le.zero) innt=innt-2
         endif
         call terp1(elo,flo(i),ehi,fhi(i),e,fle(i),innt)
      else
         fle(i)=0
      endif
   enddo
   nle=nlmax
   lnegfl=neglo.or.neghi
   enext=ehi
   if (inn.eq.1) idis=1
   return

   !--return isotropic distribution below first point.
  140 continue
   fle(1)=1
   do il=2,nle
      fle(il)=0
   enddo
   nle=1
   enext=ehi
   idis=1
   return

   !--isotropic distribution or request.
  150 continue
   fle(1)=1
   if (nle.gt.1) then
      do il=2,nle
         fle(il)=0
      enddo
      nle=1
   endif
   enext=etop
   idis=0
   return
   end subroutine hgtfle

   subroutine hgetco(fl,nl,lcd,c,lct,ltt,awr,idis,fnrm)
   !-------------------------------------------------------------------
   ! Retrieve or compute Legendre coefficients using raw data in
   ! ENDF format.  Conversion between reference systems and
   ! conversion of tabulated data to coefficients is performed by
   ! direct Gaussian quadrature of order 64. Significance of the
   ! results is reduced to reflect precision of calculation.
   !      nl   on entry, maximum number of coefficients desired
   !      nl   on return, number of coefficients required
   !      lcd  system desired (1 for lab, 2 for cm)
   !      lct  system of raw data
   !      ltt  format of raw data (1 for coefficients, 2 for tabulated)
   !      awr  atomic weight ratio
   !      fnrm on return, integral of a tabulated distribution
   ! Tabulated data: exact panel integration with the law of the table
   ! and normalization (see below) (DLA, IAEA, 20 Oct 2026)
   !-------------------------------------------------------------------
   use util  ! provides error
   use mathm ! provides legndr
   use endf  ! provides terpa
   ! externals
   integer::nl,lcd,lct,ltt,idis
   real(kr)::fl(*),c(*),awr,fnrm
   ! internals
   integer::l,np,il,ipc,irc,iq,ip,nlz,j
   real(kr)::x,y,xnext,xn
   integer::nr,ib,i,jr,it
   real(kr)::x1,x2,y1,y2,w
   real(kr)::p(65)
   real(kr),dimension(64),parameter::qp=(/&
     -9.99305042E-01_kr,-9.96340117E-01_kr,-9.91013371E-01_kr,&
     -9.83336254E-01_kr,-9.73326828E-01_kr,-9.61008800E-01_kr,&
     -9.46411375E-01_kr,-9.29569172E-01_kr,-9.10522137E-01_kr,&
     -8.89315446E-01_kr,-8.65999398E-01_kr,-8.40629296E-01_kr,&
     -8.13265315E-01_kr,-7.83972359E-01_kr,-7.52819907E-01_kr,&
     -7.19881850E-01_kr,-6.85236313E-01_kr,-6.48965471E-01_kr,&
     -6.11155355E-01_kr,-5.71895646E-01_kr,-5.31279464E-01_kr,&
     -4.89403146E-01_kr,-4.46366017E-01_kr,-4.02270158E-01_kr,&
     -3.57220158E-01_kr,-3.11322872E-01_kr,-2.64687162E-01_kr,&
     -2.17423644E-01_kr,-1.69644420E-01_kr,-1.21462819E-01_kr,&
     -7.29931218E-02_kr,-2.43502927E-02_kr, 2.43502927E-02_kr,&
      7.29931218E-02_kr, 1.21462819E-01_kr, 1.69644420E-01_kr,&
      2.17423644E-01_kr, 2.64687162E-01_kr, 3.11322872E-01_kr,&
      3.57220158E-01_kr, 4.02270158E-01_kr, 4.46366017E-01_kr,&
      4.89403146E-01_kr, 5.31279464E-01_kr, 5.71895646E-01_kr,&
      6.11155355E-01_kr, 6.48965471E-01_kr, 6.85236313E-01_kr,&
      7.19881850E-01_kr, 7.52819907E-01_kr, 7.83972359E-01_kr,&
      8.13265315E-01_kr, 8.40629296E-01_kr, 8.65999398E-01_kr,&
      8.89315446E-01_kr, 9.10522137E-01_kr, 9.29569172E-01_kr,&
      9.46411375E-01_kr, 9.61008800E-01_kr, 9.73326828E-01_kr,&
      9.83336254E-01_kr, 9.91013371E-01_kr, 9.96340117E-01_kr,&
      9.99305042E-01_kr/)
   real(kr),dimension(64),parameter::qw=(/&
      1.78328072E-03_kr, 4.14703326E-03_kr, 6.50445797E-03_kr,&
      8.84675983E-03_kr, 1.11681395E-02_kr, 1.34630479E-02_kr,&
      1.57260305E-02_kr, 1.79517158E-02_kr, 2.01348232E-02_kr,&
      2.22701738E-02_kr, 2.43527026E-02_kr, 2.63774697E-02_kr,&
      2.83396726E-02_kr, 3.02346571E-02_kr, 3.20579284E-02_kr,&
      3.38051618E-02_kr, 3.54722133E-02_kr, 3.70551285E-02_kr,&
      3.85501532E-02_kr, 3.99537411E-02_kr, 4.12625632E-02_kr,&
      4.24735151E-02_kr, 4.35837245E-02_kr, 4.45905582E-02_kr,&
      4.54916279E-02_kr, 4.62847966E-02_kr, 4.69681828E-02_kr,&
      4.75401657E-02_kr, 4.79993886E-02_kr, 4.83447622E-02_kr,&
      4.85754674E-02_kr, 4.86909570E-02_kr, 4.86909570E-02_kr,&
      4.85754674E-02_kr, 4.83447622E-02_kr, 4.79993886E-02_kr,&
      4.75401657E-02_kr, 4.69681828E-02_kr, 4.62847966E-02_kr,&
      4.54916279E-02_kr, 4.45905582E-02_kr, 4.35837245E-02_kr,&
      4.24735151E-02_kr, 4.12625632E-02_kr, 3.99537411E-02_kr,&
      3.85501532E-02_kr, 3.70551285E-02_kr, 3.54722133E-02_kr,&
      3.38051618E-02_kr, 3.20579284E-02_kr, 3.02346571E-02_kr,&
      2.83396726E-02_kr, 2.63774697E-02_kr, 2.43527026E-02_kr,&
      2.22701738E-02_kr, 2.01348232E-02_kr, 1.79517158E-02_kr,&
      1.57260305E-02_kr, 1.34630479E-02_kr, 1.11681395E-02_kr,&
      8.84675983E-03_kr, 6.50445797E-03_kr, 4.14703326E-03_kr,&
      1.78328072E-03_kr/)
   real(kr),parameter::toler=1.e-6_kr
   real(kr),parameter::rtoler=1.e6_kr
   real(kr),parameter::half=0.5e0_kr
   integer,parameter::nqp=64
   integer,parameter::nlmax=65
   real(kr),parameter::zero=0

   !--determine representation
   l=nl-1
   fnrm=1
   if (nl.gt.nlmax)&
     call error('hgetco','limited to 64 legendre coefficients.',' ')
   if (ltt.eq.2) go to 110
   if (lcd.eq.1.and.lct.ne.1) go to 110
   if (lcd.eq.2.and.lct.lt.2) go to 110

   !--retrieve coefficients from raw data
   np=nint(c(5))+1
   fl(1)=1
   do il=2,nl
      if (il.le.np) then
         fl(il)=c(il+5)
      else
         fl(il)=0
      endif
   enddo
   if (np.lt.nl) nl=np
   return

   !--integrate for fl in desired system
  110 continue
   fl(1)=1
   do il=2,nl
      fl(il)=0
   enddo

   ! tabulated distribution (ltt=2): Legendre moments integrated
   ! panel by panel with the interpolation law of the table (64 Gauss
   ! points in each panel: exact for lin-lin and histogram tables) and
   ! divided by the integral of the table.  The original code sampled
   ! the table at the 64 Gauss points of [-1,1] without normalization:
   ! for forward-peaked tables the moments were wrong (FENDL-3.2d
   ! Gd-156 elastic at 200 MeV: fl(2)=1.00078 instead of 0.99527,
   ! elastic heating 6.8 and damage 3.4 times too low).  Logarithmic
   ! laws with x<=0 or y<=0 are taken as linear.  The integral of the
   ! table is returned in fnrm (message in hnorm).
   ! (DLA, IAEA, 20 Oct 2026)
   if (ltt.eq.2) then
      if (lcd.eq.2.and.lct.eq.1)&
        call error('hgetco','lab to cm conversion not coded.',' ')
      nr=nint(c(5))
      np=nint(c(6))
      ib=6+2*nr
      fnrm=0
      jr=1
      do i=1,np-1
         x1=c(ib+2*i-1)
         y1=c(ib+2*i)
         x2=c(ib+2*i+1)
         y2=c(ib+2*i+2)
         do while (i+1.gt.nint(c(5+2*jr)).and.jr.lt.nr)
            jr=jr+1
         enddo
         it=nint(c(6+2*jr))
         if (x2.le.x1) cycle
         if ((it.eq.3.or.it.eq.5).and.x1.le.zero) it=2
         if ((it.eq.4.or.it.eq.5).and.(y1.le.zero.or.y2.le.zero)) it=2
         if (it.lt.1.or.it.gt.5) it=2
         do iq=1,nqp
            x=(x1+x2)/2+(x2-x1)/2*qp(iq)
            w=(x2-x1)/2*qw(iq)
            call terp1(x1,y1,x2,y2,x,y,it)
            xn=x
            if (lcd.eq.1.and.lct.ge.2)&
              xn=(1+awr*x)/sqrt(1+awr*awr+2*awr*x)
            call legndr(xn,p,l)
            fnrm=fnrm+w*y
            do il=2,nl
               fl(il)=fl(il)+w*y*p(il)
            enddo
         enddo
      enddo
      if (fnrm.gt.zero) then
         do il=2,nl
            fl(il)=fl(il)/fnrm
         enddo
      endif
      go to 120
   endif

   ipc=2
   irc=1
   do iq=1,nqp
      x=qp(iq)

      !--compute scattering probability
      if (ltt.ne.2) then
         ! from coefficients
         np=nint(c(5))
         call legndr(x,p,np)
         y=half
         do ip=1,np
            y=(2*ip+1)*p(ip+1)*c(ip+6)/2+y
         enddo
      else
         ! from tabular data
         call terpa(y,x,xnext,idis,c,ipc,irc)
      endif

      !--multiply scattering probability by legendre polynomials
      !--in desired system and accumulate
      xn=x
      if (lcd.eq.2.and.lct.eq.1)&
        call error('hgetco','lab to cm conversion not coded.',' ')
      if (lcd.eq.1.and.lct.ge.2)&
        xn=(1+awr*x)/sqrt(1+awr*awr+2*awr*x)
      call legndr(xn,p,l)
      y=y*qw(iq)
      do il=2,nl
         fl(il)=fl(il)+y*p(il)
      enddo
   enddo

   !--reduce number of significant figures
   !--and count number of coefficients required
  120 continue
   nlz=1
   do il=2,nl
      j=nint(fl(il)*rtoler)
      fl(il)=j*toler
      if (abs(fl(il)).gt.zero) nlz=il
   enddo
   nl=nlz
   return
   end subroutine hgetco

   subroutine hnull(lnul,mfd,mtd,e)
   !-------------------------------------------------------------------
   ! Warning, once per mt, for a tabulated angular distribution with
   ! zero integral (no distribution in the data): the table is skipped
   ! (hgtfle interpolates between the neighbouring tables and keeps the
   ! last valid one above them; isotropic if no table is valid).
   ! (DLA, IAEA, 21 Oct 2026)
   !-------------------------------------------------------------------
   use util ! provides mess
   ! externals
   integer::lnul,mfd,mtd
   real(kr)::e
   ! internals
   character(60)::strng,strng2

   if (lnul.ne.0) return
   write(strng,'(''*** WARNING mf'',i2,'' mt'',i4,&
     &'': WRONG ANGULAR DISTRIBUTION'')') mfd,mtd
   write(strng2,'(''zero table at'',1p,e10.3,&
     &'' ev SKIPPED (further not listed)'')') e
   call mess('hgtfle',strng,strng2)
   lnul=1
   return
   end subroutine hnull

   subroutine hnorm(fnrm,lnrm,mfd,mtd,e)
   !-------------------------------------------------------------------
   ! Message, once per mt, when the integral of a tabulated angular
   ! distribution differs from 1 by more than 1e-3 (the moments are
   ! normalized in hgetco).
   ! (DLA, IAEA, 20 Oct 2026)
   !-------------------------------------------------------------------
   use util ! provides mess
   ! externals
   integer::lnrm,mfd,mtd
   real(kr)::fnrm,e
   ! internals
   character(60)::strng
   real(kr),parameter::tol=1.e-3_kr

   if (lnrm.ne.0) return
   if (abs(fnrm-1).le.tol) return
   write(strng,'(''mf'',i2,'' mt'',i4,'' table at'',1p,e10.3,&
     &'' ev: integral'',0p,f9.5)') mfd,mtd,e,fnrm
   call mess('hgtfle',strng,'normalized (further tables not listed)')
   lnrm=1
   return
   end subroutine hnorm

   subroutine hconvr(nin,nout,nscr)
   !-------------------------------------------------------------------
   ! Convert photon transition probability arrays (LO=2), if any,
   ! to photon yields (LO=1).  Add MT456 if necessary.
   ! copy all other sections in this material.
   !-------------------------------------------------------------------
   use util ! provides error,mess
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,nout,nscr
   ! internals
   integer::l2flg,imax,lmax,i,istor,nb,nw,j,lg,mt0,mt0old,n,jm1
   integer::kk,k,ii,kp1,l,ja,jb,lm1,ip1,mtl,no455,lnu
   integer::mf,mt,l1,l2,n1,n2,nnu,imax2
   integer::i10,maths,mtnow,mtmess,mttst,nn
   integer::m1,m2,nmf3,nmf12
   integer,parameter::nqmx=450
   real(kr)::g,ei,p,ysum,eja,ejb,yy,tsave
   character(60)::strng
   integer::ngam(300)
   integer::mtq(nqmx)
   real(kr)::eeq(nqmx)
   ! QM, QI, LR of the MF3 sections and levels reached by the cascade
   ! (DLA, IAEA, 20 Dec 2026)
   real(kr)::qmth(nqmx),qith(nqmx)
   integer::lrth(nqmx),kgs,nqdef,nolev,mtolev
   logical,dimension(:),allocatable::have
   real(kr),dimension(:),allocatable::scr
   ! longer lists (DLA, IAEA, 20 Dec 2026)
   real(kr),dimension(:),allocatable::sgrow
   real(kr),dimension(:),allocatable::e,eg,es,y,aa,r
   ! lo=2 cascade: transition probabilities TP kept for the propagation
   ! of the level populations (DLA, IAEA, 3 Nov 2026)
   real(kr),dimension(:),allocatable::tpr
   integer::nmiss3,k3,ngpb3
   real(kr)::emiss3,gpb3
   character(66)::strng3
   real(kr),dimension(:),allocatable::nu,tmpnu
   real(kr),parameter::zero=0

   !--initialize
   mt0=0
   mt0old=0
   l2flg=0
!   imax=49
   imax=50
   lmax=500
   do i=1,imax
      ngam(i)=0
   enddo
   istor=0
   ! kkerma=3 conversion energies (DLA, IAEA, 3 Nov 2026)
   econv=0
   nconv3=0
   allocate(scr(npage+50))
   nsh=0
   nsc=0

   !--check for consistancy between mf3 mt's and, if present, mf12
   !  mt's.  if any discrete inelastic levels are defined, we expect
   !  to a sequential list of mt values from 51 to a maximum of 90.
   !  Furthermore, for version 6 formatted endf files there may be
   !  sequential mt values from 600 to a maximum of 648, 650 to a
   !  maximum of 698, 700 to a maximum of 748, 750 to a maximum of
   !  798 and 800 to a maximum of 848 and 876 to 891 for outgoing
   !  protons, deuterons, tritons, 3He, alpha particles and the (n,2n)
   !  reaction, respectively.  The allowed mt interval for version 5
   !  formatted files differs, and is accounted for in the coding that
   !  follows.  The absence of an expected mf3 mt section is flagged
   !  as an error condition; the absence of an expected mf12 mt section
   !  is noted in a message since, while unusual, may be normal.
   mtq=0
   eeq=0
   mtnow=0
   mtmess=0
   i10=0
   nmf3=0
   nmf12=0
  10 continue
   call contio(nin,0,0,scr,nb,nw)
   if (i10.eq.0) then
      i10=1
      maths=math
   endif
   ! an FEND record (mf=0) is skipped here; it was taken as
   ! mf<3 and tofend skipped the whole next file, and the TEND (math=-1)
   ! was not caught, so a material ending after its MF3/MF12 files was
   ! read past the end of the tape (DLA, IAEA, 16 Oct 2026)
   if (math.le.0) go to 20
   if (mfh.eq.0) go to 10
   if (mfh.lt.3 .or. (mfh.gt.3.and.mfh.lt.12)) then
       call tofend(nin,0,0,scr)
       go to 10
   endif
   if (mfh.gt.12) go to 20
   if (mfh.eq.3) then
      if (mth.eq.51.or.                                                &
          (iverf.ge.6.and.(mth.eq.601.or.mth.eq.651.or.mth.eq.701.or.  &
                           mth.eq.751.or.mth.eq.801.or.mth.eq.876)).or.&
          (iverf.le.5.and.(mth.eq.701.or.mth.eq.721.or.mth.eq.741.or.  &
                           mth.eq.761.or.mth.eq.781))) then
         mtnow=mth
      elseif ((mth.gt.51.and.mth.lt.91).or.                 &
              (iverf.ge.6.and.mth.gt.601.and.mth.lt.648).or.&
              (iverf.ge.6.and.mth.gt.651.and.mth.lt.698).or.&
              (iverf.ge.6.and.mth.gt.701.and.mth.lt.748).or.&
              (iverf.ge.6.and.mth.gt.751.and.mth.lt.798).or.&
              (iverf.ge.6.and.mth.gt.801.and.mth.lt.848).or.&
              (iverf.ge.6.and.mth.gt.876.and.mth.lt.890).or.&
              (iverf.le.5.and.mth.gt.701.and.mth.lt.718).or.&
              (iverf.le.5.and.mth.gt.721.and.mth.lt.738).or.&
              (iverf.le.5.and.mth.gt.741.and.mth.lt.758).or.&
              (iverf.le.5.and.mth.gt.761.and.mth.lt.778).or.&
              (iverf.le.5.and.mth.gt.781.and.mth.lt.798)) then
         if (mtnow+1.ne.mth) then
            mtmess=1
            write(strng,'(''mf3, mt'',i2,'' is missing'')')mth-1
            call mess('hconvr',strng,'')
         endif
         mtnow=mth
      endif
      call contio(nin,0,0,scr,nb,nw)
      nmf3=nmf3+1
      mtq(nmf3)=mth
      eeq(nmf3)=scr(2)
      qmth(nmf3)=scr(1)
      qith(nmf3)=scr(2)
      lrth(nmf3)=nint(scr(4))
      call tosend(nin,0,0,scr)
      go to 10
   elseif (mfh.eq.12) then
      if (mth.eq.51.or.                                                &
          (iverf.ge.6.and.(mth.eq.601.or.mth.eq.651.or.mth.eq.701.or.  &
                           mth.eq.751.or.mth.eq.801.or.mth.eq.876)).or.&
          (iverf.le.5.and.(mth.eq.701.or.mth.eq.721.or.mth.eq.741.or.  &
                           mth.eq.761.or.mth.eq.781))) then
         mtnow=mth
      elseif ((mth.gt.51.and.mth.lt.91).or.                 &
              (iverf.ge.6.and.mth.gt.601.and.mth.lt.648).or.&
              (iverf.ge.6.and.mth.gt.651.and.mth.lt.698).or.&
              (iverf.ge.6.and.mth.gt.701.and.mth.lt.748).or.&
              (iverf.ge.6.and.mth.gt.751.and.mth.lt.798).or.&
              (iverf.ge.6.and.mth.gt.801.and.mth.lt.848).or.&
              (iverf.ge.6.and.mth.gt.876.and.mth.lt.890).or.&
              (iverf.le.5.and.mth.gt.701.and.mth.lt.718).or.&
              (iverf.le.5.and.mth.gt.721.and.mth.lt.738).or.&
              (iverf.le.5.and.mth.gt.741.and.mth.lt.758).or.&
              (iverf.le.5.and.mth.gt.761.and.mth.lt.778).or.&
              (iverf.le.5.and.mth.gt.781.and.mth.lt.798)) then
         if (mtnow+1.ne.mth) then
            write(strng,'(''mf12, mt'',i2,'' may be missing'')')mth-1
            call mess('hconvr',strng,&
                               'discrete photon data may be incomplete')
         endif
         mtnow=mth
      endif
      nmf12=nmf12+1
      call tosend(nin,0,0,scr)
      go to 10
   endif
   if (mtmess.ne.0) then
      call error('hconvr',&
                 'missing mf3 mt''s, probable endf error','')
   endif

   !--mt checks are done, rewind the endf tape and position
   !  at the first record for this material
  20 continue
   call repoz(nin)
   call findf(maths,1,451,nin)

   !--loop over all sections of this material
  110 continue
   call contio(nin,0,0,scr,nb,nw)
   if (mfh.eq.0.and.math.ne.0) go to 130
   if (mfh.eq.1) go to 550
   if (mfh.eq.12.and.mth.ne.460) go to 120
   if (math.eq.1149.and.mfh.eq.13.and.mth.ge.51.and.iverf.lt.5)&
     go to 140
   if (math.eq.1150.and.mfh.eq.13.and.mth.le.54.and.iverf.lt.5)&
     go to 140
   if (mfh.eq.14.and.l2flg.eq.1) go to 500
   call contio(0,nout,nscr,scr,nb,nw)
   if (math.eq.0) go to 600
   call tosend(nin,nout,nscr,scr)
   go to 110
  120 continue
   if (l1h.eq.2) go to 150
   call contio(0,nout,nscr,scr,nb,nw)
   call tosend(nin,nout,nscr,scr)
   go to 110
  130 continue
   call contio(0,nout,nscr,scr,nb,nw)
   go to 110
  140 continue
   call tosend(nin,0,0,scr)
   write(strng,'(''gamma prod patch made for mt '',i3)') mth
   call mess('hconvr',strng,' ')
   go to 110

   !--allocate storage
  150 continue
   if (istor.eq.0) then
      istor=1
      imax2=imax*imax
      allocate(e(imax))
      if (.not.allocated(have)) allocate(have(imax))
      allocate(eg(lmax))
      allocate(es(lmax))
      allocate(y(lmax))
      allocate(aa(imax2))
      allocate(tpr(imax2))
      tpr=0
      allocate(r(imax2))
      e(1)=0
      do i=1,imax2
         r(i)=0
         aa(i)=0
      enddo
      do i=1,imax
         r(imax*(i-1)+i)=1
      enddo
   endif

   !--convert transition probability array to yields
   za=c1h
   awr=c2h
   lg=l2h
   g=1
   l2flg=1
   l=1
   call listio(nin,0,0,scr(l),nb,nw)
   ! a list longer than one page: scr enlarged to the whole record and
   ! all the pages read into it.  The next pages
   ! overwrote the heap beyond the npage+50 words of scr (DLA, IAEA, 20 Dec 2026)
   if (6+nint(scr(5)).gt.size(scr)) then
      allocate(sgrow(6+nint(scr(5))+50))
      sgrow(1:nw)=scr(1:nw)
      call move_alloc(sgrow,scr)
   endif
   l=l+nw
   do while (nb.ne.0)
      call moreio(nin,0,0,scr(l),nb,nw)
      l=l+nw
   enddo

   !--set base value for mt0
   if (mth.ge.51.and.mth.le.91.and.mt0.ne.49) mt0=49
   if (iverf.ge.6) then
      if (mth.ge.601.and.mth.le.649.and.mt0.ne.599) mt0=599
      if (mth.ge.651.and.mth.le.699.and.mt0.ne.649) mt0=649
      if (mth.ge.701.and.mth.le.749.and.mt0.ne.699) mt0=699
      if (mth.ge.751.and.mth.le.799.and.mt0.ne.749) mt0=749
      if (mth.ge.801.and.mth.le.849.and.mt0.ne.799) mt0=799
      if (mth.ge.876.and.mth.le.891.and.mt0.ne.874) mt0=874
   elseif (iverf.le.5) then
      if (mth.ge.701.and.mth.le.719.and.mt0.ne.699) mt0=699
      if (mth.ge.721.and.mth.le.739.and.mt0.ne.719) mt0=719
      if (mth.ge.741.and.mth.le.759.and.mt0.ne.739) mt0=739
      if (mth.ge.761.and.mth.le.779.and.mt0.ne.759) mt0=759
      if (mth.ge.781.and.mth.le.799.and.mt0.ne.779) mt0=779
   endif

   !--load the e(_) array with mf3 -q.  Will overwrite with mf12
   !  mt data when possible (which should be always but if there
   !  is a missing mf12 mt, we're covered).
   if (mt0.ne.mt0old) then
      e=0
      mt0old=mt0
      m1=mt0+2
      if (mt0.eq.49) then
         m2=91
      elseif (iverf.ge.6.and.mt0.ne.874) then
         m2=m1+48
      elseif (iverf.ge.6.and.mt0.eq.874) then
         m2=m1+15
      elseif (iverf.le.5) then
         m2=m1+17
      endif
      ! level energies: QM - QI, with the QM of the sections of this
      ! family without break-up (LR=0).  The threshold (Ethr*A/(A+1),
      ! i.e. -QI) was the level energy only for inelastic scattering of
      ! a target in its ground state: (n,p), (n,a) ... families and
      ! isomeric targets gave transitions to unknown levels (FENDL-3.2d
      ! Fe-56 MT801: 0.238 instead of 0.564 MeV).  Kept, with a message,
      ! where no QM can be used.  The branchings of the previous family
      ! are cleared: a level of this family without its own section
      ! took those of the previous family ((DLA, IAEA, 20 Dec 2026))
      aa=0
      tpr=0
      have=.false.
      have(1)=.true.
      kgs=0
      do nn=1,nmf3
         if (kgs.eq.0.and.mtq(nn).gt.mt0.and.mtq(nn).le.m2.and.&
           lrth(nn).eq.0) kgs=nn
      enddo
      nqdef=0
      nn=1
      mttst=-1
      do while (mttst.lt.m2.and.nn.le.nmf3)
         mttst=mtq(nn)
         if (mttst.ge.m1.and.mttst.le.m2) then
            e(mttst-mt0)=-1
            if (kgs.gt.0) e(mttst-mt0)=qmth(kgs)-qith(nn)
            if (e(mttst-mt0).lt.zero) then
               e(mttst-mt0)=-eeq(nn)
               nqdef=nqdef+1
            endif
         endif
         nn=nn+1
      enddo
      if (nqdef.gt.0) then
         write(strng3,'(''mf3 mt'',i3,''-'',i3,'':'',i3,&
           &'' level energies from -qi'')') m1,m2,nqdef
         call mess('hconvr',strng3,'no qm of a level without break-up')
      endif
   endif
   j=mth-mt0
   e(j)=scr(1)
   have(j)=.true.
   n=n2h
   jm1=j-1
   ngpb3=0
   gpb3=0
   nmiss3=0
   emiss3=0
   nolev=0
   do k=1,jm1
      aa((k-1)*imax+j)=0
      tpr((k-1)*imax+j)=0
   enddo
   ! each transition goes to one level only, the nearest one within
   ! 1.e-4 of ES.  The levels were searched for a transition instead:
   ! two levels closer than the tolerance took the same one (level and
   ! cascade counted twice), and only the first of two transitions with
   ! the same ES was used (DLA, IAEA, 17 Dec 2026)
   do i=1,n
      ei=scr(6+(lg+1)*i-lg)
      k3=0
      if (ei.eq.zero) then
         k3=1
      else
         do k=1,jm1
            if (abs(ei-e(k))/ei.le.0.0001_kr) then
               if (k3.eq.0) then
                  k3=k
               else if (abs(ei-e(k)).lt.abs(ei-e(k3))) then
                  k3=k
               endif
            endif
         enddo
      endif
      if (k3.eq.0) then
         ! transition to a level not found among the levels of this
         ! reaction: ignored, with a warning (DLA, IAEA, 3 Nov 2026)
         nmiss3=nmiss3+1
         emiss3=ei
      else
         p=scr(7+(lg+1)*i-lg)
         g=1
         if (lg.eq.2) g=scr(6+(lg+1)*i)
         ! GP outside [0,1]: evaluation error, used as given, warning
         ! (DLA, IAEA, 3 Nov 2026)
         if (g.lt.zero.or.g.gt.1) then
            ngpb3=ngpb3+1
            gpb3=g
         endif
         aa((k3-1)*imax+j)=aa((k3-1)*imax+j)+p*g
         tpr((k3-1)*imax+j)=tpr((k3-1)*imax+j)+p
         ! a level without its own lo=2 section: its photons are not
         ! known ((DLA, IAEA, 20 Dec 2026))
         if (.not.have(k3)) then
            nolev=nolev+1
            mtolev=mt0+k3
         endif
      endif
   enddo
   do kk=1,jm1
      k=jm1-kk+1
      r((k-1)*imax+j)=tpr((k-1)*imax+j)
      if (k.ne.jm1) then
         kp1=k+1
         do ii=kp1,jm1
            ! the population of level k reached through level ii is
            ! propagated with the transition probability TP(ii->k),
            ! photon or conversion (ENDF-102 12.2.2); LANL used
            ! TP*GP, which loses the cascade below converted
            ! transitions when LG=2 (DLA, IAEA, 3 Nov 2026)
            r((k-1)*imax+j)=r((k-1)*imax+j)&
              +r((ii-1)*imax+j)*tpr((k-1)*imax+ii)
         enddo
      endif
   enddo
   if (ngpb3.gt.0) then
      write(strng3,'(''mf12 mt'',i3,'':'',i3,'' gp outside [0,1], e.g.'',&
        &1p,e10.3)') mth,ngpb3,gpb3
      call mess('hconvr',strng3,'evaluation error: used as given (lo=2)')
   endif
   if (nmiss3.gt.0) then
      write(strng3,'(''mf12 mt'',i3,'':'',i3,'' transitions to unknown'',&
        &'' level es='',1p,e10.3)') mth,nmiss3,emiss3
      call mess('hconvr',strng3,'transition ignored (lo=2)')
   endif
   if (nolev.gt.0) then
      write(strng3,'(''mf12 mt'',i3,'':'',i3,'' transitions to mt'',i3,&
        &'' (no lo=2 section)'')') mth,nolev,mtolev
      call mess('hconvr',strng3,'photons of that level not given')
   endif
   l=0
   ysum=0
   do i=2,j
      ja=j+2-i
      eja=e(ja)
      do ii=1,jm1
         jb=j-ii
         ejb=e(jb)
         yy=aa((jb-1)*imax+ja)*r((ja-1)*imax+j)
         if (yy.gt.zero) then
            l=l+1
            if (l.gt.lmax) then
               call error('hconvr','too many lo=2 gammas',' ')
            endif
            eg(l)=eja-ejb
            es(l)=eja
            y(l)=yy
            ysum=ysum+y(l)
         endif
      enddo
   enddo
   ! kkerma=3: energy of the conversion electrons of the cascade
   ! from this level (LG=2, GP<1), deposited locally: sum over the
   ! transitions of P*TP*(1-GP)*Eg; zero when GP=1 or LG=1, whatever
   ! the normalization of the TP (DLA, IAEA, 3 Nov 2026)
   if (mth.ge.1.and.mth.le.999) then
      tsave=0
      do ja=j,2,-1
         do jb=1,ja-1
            yy=(tpr((jb-1)*imax+ja)-aa((jb-1)*imax+ja))&
              *r((ja-1)*imax+j)
            if (yy.gt.zero) tsave=tsave+yy*(e(ja)-e(jb))
         enddo
      enddo
      econv(mth)=tsave
      if (econv(mth).gt.1.e-3_kr*e(j)) nconv3=nconv3+1
   endif
   e(1)=0

   !--arrange gamma energies in descending order
   if (l.gt.1) then
      lm1=l-1
      do i=1,lm1
         ip1=i+1
         do ii=ip1,l
            if (eg(i).lt.eg(ii)) then
               tsave=eg(i)
               eg(i)=eg(ii)
               eg(ii)=tsave
               tsave=y(i)
               y(i)=y(ii)
               y(ii)=tsave
               tsave=es(i)
               es(i)=es(ii)
               es(ii)=tsave
            endif
         enddo
      enddo
   endif

   !--output computed yields in endf lo=1 format
   scr(1)=za
   scr(2)=awr
   scr(3)=1
   scr(4)=0
   scr(5)=l
   scr(6)=0
   mtl=49
   if (iverf.le.5.and.mth.ge.700) mtl=649
   if (iverf.ge.6.and.mth.ge.600) mtl=549
   ngam(mth-mtl)=l
   call contio(0,nout,nscr,scr,nb,nw)
   ! output tab1 sum record
   if (l.gt.1) then
      scr(1)=0
      scr(2)=0
      scr(3)=0
      scr(5)=1
      scr(6)=2
      scr(7)=2
      scr(8)=2
      scr(9)=ebot
      scr(10)=ysum
      scr(11)=etop
      scr(12)=ysum
      nw=12
      call tab1io(0,nout,nscr,scr,nb,nw)
   endif
   ! output rest of tab1 records
   do i=1,l
      scr(1)=eg(i)
      scr(2)=es(i)
      scr(3)=0
      scr(4)=2
      scr(5)=1
      scr(6)=2
      scr(7)=2
      scr(8)=2
      scr(9)=ebot
      scr(10)=y(i)
      scr(11)=etop
      scr(12)=y(i)
      nw=12
      call tab1io(0,nout,nscr,scr,nb,nw)
   enddo

   !--copy send record and loop over remaining sections.
   call contio(nin,nout,nscr,scr,nb,nw)
   go to 110

   !--angular distributions
  500 continue
   if (mth.ge.51.and.mth.le.90) then
      scr(3)=1
      scr(4)=0
      scr(6)=0
      scr(5)=ngam(mth-50)
      call contio(0,nout,nscr,scr,nb,nw)
      call tosend(nin,0,0,scr)
      call asend(nout,nscr)
   else
      call contio(0,nout,nscr,scr,nb,nw)
      call tosend(nin,nout,nscr,scr)
   endif
   go to 110

   !--file1.  add 456=452 if necessary.
  550 continue
   call contio(0,nout,nscr,scr,nb,nw)
   call tosend(nin,nout,nscr,scr)
   no455=0
   call contio(nin,nout,nscr,scr,nb,nw)
   if (mfh.eq.0) go to 110
   if (mth.ne.452) go to 595
!   nnu=9999
!   allocate(nu(nnu))
   if(allocated(tmpnu))deallocate(tmpnu)
   allocate(tmpnu(npage+46))
   l=1
   lnu=l2h
!   if (lnu.eq.1) call listio(nin,nout,nscr,nu(l),nb,nw)
!   if (lnu.eq.2) call tab1io(nin,nout,nscr,nu(l),nb,nw)
   if (lnu.eq.1) then
      call listio(nin,nout,nscr,tmpnu(l),nb,nw)
   elseif (lnu.eq.2) then
      call tab1io(nin,nout,nscr,tmpnu(l),nb,nw)
   endif
   nnu=nb+nw+1
   if (allocated(nu))deallocate(nu)
   allocate(nu(nnu))
   nu(1:nw)=tmpnu(1:nw)
   do while (nb.ne.0)
      l=l+nw
      if (l.gt.nnu) call error('hconvr',&
        'exceeded storage for nubar',' ')
      call moreio(nin,nout,nscr,nu(l),nb,nw)
   enddo
   call tosend(nin,nout,nscr,scr)
  565 continue
   call contio(nin,0,0,scr,nb,nw)
   if (mth.eq.456) go to 590
   if (mth.eq.0.and.no455.eq.0) go to 570
   if (mfh.eq.0) go to 590
   if (mth.eq.455) no455=1
   if (mth.gt.456.and.no455.eq.0) go to 570
   call contio(0,nout,nscr,scr,nb,nw)
   call tosend(nin,nout,nscr,scr)
   go to 565
  570 continue
   if (no455.eq.1) go to 590
   mf=mfh
   mt=mth
   l1=l1h
   l2=l2h
   n1=n1h
   n2=n2h
   mfh=1
   mth=456
   scr(3)=0
   scr(4)=lnu
   scr(5)=0
   scr(6)=0
   l=1
   call contio(0,nout,nscr,scr,nb,nw)
   if (lnu.eq.1) call listio(0,nout,nscr,nu(l),nb,nw)
   if (lnu.eq.2) call tab1io(0,nout,nscr,nu(l),nb,nw)
   do while (nb.ne.0)
      l=l+nw
      if (l.gt.nnu) call error('hconvr',&
        'exceeded storage for nubar',' ')
      call moreio(0,nout,nscr,nu(l),nb,nw)
   enddo
   call asend(nout,nscr)
   mfh=mf
   mth=mt
   scr(3)=l1
   scr(4)=l2
   scr(5)=n1
   scr(6)=n2
  590 continue
   call contio(0,nout,nscr,scr,nb,nw)
   deallocate(nu)
   if (mfh.eq.0) go to 110
  595 continue
   call tofend(nin,nout,nscr,scr)
   go to 110

   !--conver is finished.
  600 continue
   if (kkerma.eq.3.and.nconv3.gt.0) then
      write(strng,'(''kkerma=3:'',i4,'' levels (lo=2, lg=2) with'',&
        &'' conversion'')') nconv3
      call mess('hconvr',strng,&
        'energy not in photons added to the group upper limit')
   endif
   if (istor.gt.0) then
      deallocate(e)
      deallocate(eg)
      deallocate(es)
      deallocate(y)
      deallocate(aa)
      deallocate(tpr)
      deallocate(r)
   endif
   deallocate(scr)
   return
   end subroutine hconvr

   subroutine hgam102(e,ebar,dame,disc102,c,irec,zp,ap,zt,at)
   !-------------------------------------------------------------------
   ! Process the relativistic discrete gamma or its recoil as given in
   ! mf6/mt102 for H-1 in the ENDF/B-VII.1 & ENDF/B-VIII.0 using
   ! law2/law4 for the primary photon/recoil in the ground state
   ! n + 1-H-1 --> 1-H-2 + gamma
   ! (DLA, IAEA)
   !-------------------------------------------------------------------
   use endf ! terpa
   ! externals
   integer::irec
   real(kr)::e,ebar,dame,disc102,zp,ap,zt,at
   real(kr)::c(*)
   ! internals
   real(kr)::er,eg2,enext,yld
   integer::idisc,ip,ir

   !--interpolate yield
   ip=2
   ir=1
   call terpa(yld,e,enext,idisc,c(1),ip,ir)

   if (irec.eq.0) then
      ebar=disc102+e*awr/(1+awr)
      dame=0
   else
      !--include recoil energy plus photon "kick" energy
      er=e/(awr+1)
      eg2=yld*disc102*disc102*rtm/2
      ebar=er+eg2
      dame=df(ebar,zp,ap,zt,at)
   endif
   return
   end subroutine hgam102

   subroutine gheat(iold,inew,nscr)
   !-------------------------------------------------------------------
   ! Subtract energy carried away by gammas.
   !-------------------------------------------------------------------
   use util ! provides error,mess,loada,finda,sigfig
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   ! externals
   integer::iold,inew,nscr
   ! internals
   integer::nb,nw,mfd,mgam,nk,ik,mfc,mtc,npkk,npkt
   integer::lo,mfx,mtx,mtd,jdis,ilist,nwd,lp,lqx,idis
   integer::i,ipx,irx,nmt,mty,idx,ii,indxx,it,isave,jerr,nd
   real(kr)::afact,aw1fac,z,e,dame
   real(kr)::cerr,enxt,el,elow,ehigh,test,thresh
   real(kr)::egkr,ebar,egam,edam,damn,enext,enx,egk
   real(kr)::h,hk,cfix,eava,ebarp,xp,yp,hp,egamp,edamp
   real(kr)::damep,hx,hxp,subtot,elo,ehi,x,y
   real(kr)::en102
   real(kr),dimension(:),allocatable::sk,sd,sy
   real(kr)::c(ncrec)
   integer::kgb,kg
   integer::imt(50)
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:),allocatable::b
   real(kr),dimension(:),allocatable::d
   real(kr),dimension(:),allocatable::bufo,bufn
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::smin=1.e-9_kr
   real(kr),parameter::qtest=99.e6_kr
   real(kr),parameter::zero=0
   integer::mf6flg
   integer::mt402,mt301
   character(len=70)::strng1,strng2
   ! (DLA, IAEA, 13 Oct 2026): capture without own photon
   ! data, photons in mt3 (DLA, IAEA, 13 Oct 2026)
   real(kr),dimension(:),allocatable::p3,k3
   logical::has3,has102,l26,l27
   ! mt3 on the pendf tape (DLA, IAEA, 23 Dec 2026)
   logical::lmt3
   real(kr)::sgq
   ! damage (d3) and number (y3) of the mt3 photons; capture photon
   ! kicks for the damage and the kkerma=2 lower limit
   ! (DLA, IAEA, 18 Oct 2026)
   real(kr),dimension(:),allocatable::d3,y3
   real(kr)::dpp,ks3,ds3,ys3,fr3,dc3,e0,kin,dlt,dmin0
   integer::nfl,ndm,nmt2,imt2(50)
   logical::l26d
   integer::ip402,ip401,ip304,n3c
   real(kr)::kpp,edq,eth3,eth4,q3c,x3c,ea3,rr3,eg3,pc3,rm3,en3,en4,et
   ! mt3 photons that capture cannot have emitted (DLA, IAEA, 25 Dec 2026)
   real(kr)::df3,f3m,e3m
   integer::n3m
   real(kr),parameter::tol3m=1.e-6_kr
   ! threshold of a section = its last node with zero cross section
   ! (DLA, IAEA, 25 Dec 2026)
   real(kr)::ez,etz
   real(kr),parameter::ethsh=1.e-10_kr
   ! mt3 photons distributed (DLA, IAEA, 18 Dec 2026)
   logical::l9,lc9,l27e,lfis9
   integer::n9,n9u,n9s,n9f
   real(kr)::rem9,w9t,lft9,e9a,f9m,e9m
   real(kr)::a9t,a9,fa9,ff9,f9s,e9s
   real(kr)::b9t,b9,fb9,f9f,e9f
   real(kr),parameter::tol9=1.e-3_kr

   !--allocate buffers for loada/finda
   allocate(bufo(nbuf))
   allocate(bufn(nbuf))
   ! capture photon kicks summed over all subsections (DLA, IAEA, Oct 2026)
   allocate(sk(ne),sd(ne),sy(ne))
   sk=0
   sd=0
   sy=0
   ! (DLA, IAEA, 13 Oct 2026): photon energy (p3) and photon
   ! recoil kick (k3) produced
   ! by the lumped mt3 photon data, summed over all subsections
   ! (DLA, IAEA, 13 Oct 2026)
   allocate(p3(ne),k3(ne))
   p3=0
   k3=0
   allocate(d3(ne),y3(ne))
   d3=0
   y3=0
   nfl=0
   ndm=0
   has3=.false.
   has102=.false.

   !--find first section of mf12 or mf13
   allocate(scr(npage+50))
   mfd=3
   afact=awr/(awr+1)
   aw1fac=1/(awr+1)
   z=nint(za/1000)
   e=0
   dame=df(e,z,awr,z,awr)
   mgam=2
   hk=0
   mt301=0
   mt402=0
   if (kkerma.eq.1) then
      do i=2,npk
         if (mtp(i).eq.402) mt402=(npk-1)*2+i
      enddo
      mt301=(npk-1)*2+2
   endif
   ! is mt3 on the pendf tape?  reconr writes it, as the sum of its
   ! parts, when the evaluation gives photons for mt3
   ! (DLA, IAEA, 23 Dec 2026)
   lmt3=.false.
   call findf(matd,3,1,nin)
   do
      call contio(nin,0,0,scr,nb,nw)
      if (math.ne.matd.or.mfh.ne.3.or.mth.gt.3) exit
      if (mth.eq.3) then
         lmt3=.true.
         exit
      endif
      call tosend(nin,0,0,scr)
   enddo
  100 continue
   call contio(nscr,0,0,scr,nb,nw)
   if (mfh.eq.12) mgam=1
   if (mfh.ge.12) go to 102
   call tofend(nscr,0,0,scr)
   go to 100
  102 continue
   mfc=mfh
   mtc=mth
   call findf(matd,mfc,mtc,nscr)
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   ! weights for the mt3 photons (DLA, IAEA, 18 Dec 2026)
   kw9=npkk
   npkk=npkk+nk9
   ! fixed part of the weights (DLA, IAEA, 24 Dec 2026)
   ka9=npkk
   na9=0
   if (kchk.eq.1) na9=nk9
   npkk=npkk+na9
   ! prompt photons of fission (DLA, IAEA, 24 Dec 2026)
   kb9=npkk
   nb9=0
   if (kchk.eq.1.and.mt458.eq.1) nb9=nk9
   npkk=npkk+nb9
   if (mgam.gt.0) npkk=npkk+3
   npkt=npk-1

   !--sum all reactions found in mf12 and mf13.
   !--reconstruct redundant cross sections if needed.
   allocate(b(npage+50))
   nd=10000
   allocate(d(nd))
   if (mgam.eq.2) go to 210
  105 continue
   call contio(nscr,0,0,scr,nb,nw)
   if (mfh.gt.13) go to 250
   if (mfh.eq.0) go to 220
   if (mth.eq.0) go to 105
   if (mfh.eq.12.and.mth.eq.460) then
      call tosend(nscr,0,0,scr)
      go to 105
   endif
   ! skip over this mf/mt if photon data were already found in mf6
   if (i6p.gt.0) then
      mf6flg=0
      do i=1,i6p
         if (mt6yp(i).ne.mth) cycle
         mf6flg=1
         exit
      enddo
      if (mf6flg.ne.0) then
         write(strng1,'(''skipping mf'',i2,''/mt = '',i3)')mfh,mth
         write(strng2,'(''photons were already processed in mf6'')')
         call mess('gheat ',strng1,strng2)
         call tosend(nscr,0,0,scr)
         go to 105
      endif
   endif
   lo=l1h
   if (lo.eq.2) call error('gheat','lo=2 not coded.',' ')
   mfx=mfh
   mtd=mth
   mtx=mth
   if (mth.eq.3) mtd=1
   ! the multiplicities of the mt3 photons are multiplied by mt3 of
   ! the pendf tape.  The code took mt1 minus mt2 in two passes, each
   ! with the seven digits of the tape: where the elastic cross
   ! section is much larger than the nonelastic one the difference
   ! has few digits left, while e+q multiplies mt102, and the capture
   ! kerma (a small difference of both) had node to node noise
   ! (FENDL-3.2d Mo-98: capture heating per capture 144 to 167 eV at
   ! 467 eV; thermal mt301 of the Mo isotopes 12 to 21 eV b;
   ! inherited from LANL).  mt1 - mt2 is kept, with a message, when
   ! the tape has no mt3.  (DLA, IAEA, 23 Dec 2026)
   if (mth.eq.3.and.mfh.eq.12) then
      if (lmt3) then
         mtd=3
      else
         call mess('gheat','mt3 photons: no mt3 on the pendf tape',&
           'mt1 - mt2 used')
      endif
   endif
   if (mth.eq.3) has3=.true.
   if (mth.eq.102) has102=.true.
   if (iprint.eq.1.and.mfh.eq.12.and.idame.gt.0.and.mtd.eq.102)&
     write(nsyso,'(/&
       &'' photon energy (from yields) mf'',i2,'', mt'',i3/&
       &14x,''e'',6x,''ebar/err'',10x,''egam'',10x,''edam'',10x,&
       &''xsec'',9x,''yield'',7x,''heating'',8x,''damage'')')&
       mfh,mth
   if (iprint.eq.1.and.mfh.eq.12.and.(idame.eq.0.or.mtd.ne.102))&
     write(nsyso,'(/&
       &'' photon energy (from yields) mf'',i2,'', mt'',i3/&
       &14x,''e'',10x,''ebar'',10x,''xsec'',9x,''yield'',&
       &8x,''energy'',7x,''heating'')') mfh,mth
   if (iprint.eq.1.and.mfh.eq.13) write(nsyso,'(/&
     &'' photon energy (from xsecs) mf'',i2,'', mt'',i3/&
     &14x,''e'',10x,''ebar'',10x,''xsec'',8x,''energy'',7x,&
     &''heating'')') mfh,mth
  110 continue
   nk=n1h
   ik=0
   cerr=0
   ! check for leading or trailing zeroes to locate ranges
   ! where this partial is not defined
   e=0
   call gety1(e,enxt,jdis,y,nscr,scr)
   e=enxt
   el=sigfig(e,7,0)
   elow=big
   ehigh=0
   test=big-big/100
   do while (e.lt.test)
      call gety1(e,enxt,jdis,y,nscr,scr)
      if (y.gt.zero.and.e.lt.elow) elow=el
      if (y.gt.zero) ehigh=0
      if (ehigh.eq.zero.and.y.eq.zero) ehigh=sigfig(e,7,0)
      el=sigfig(e,7,0)
      e=enxt
   enddo
   if (ehigh.eq.zero) ehigh=sigfig(e,7,0)
   if (nk.eq.1) then
      call findf(matd,mfx,mtx,nscr)
      call contio(nscr,0,0,scr,nb,nw)
   endif
  130 continue
   e=0
   call gety1(e,thresh,jdis,y,nscr,scr)
   ilist=1
   egkr=c1h
   nwd=nd
   if (egkr.eq.zero)&
     call gambar(e,ebar,egam,edam,nendf,matd,mtx,d,nwd)
   lp=l1h
   ik=ik+1
   if (ik.eq.1) then
      sk=0
      sd=0
      sy=0
   endif
   if (iprint.eq.1.and.egkr.eq.zero) write(nsyso,&
     '(i6,''  continuum gammas'')') ik
   if (iprint.eq.1.and.egkr.gt.zero) write(nsyso,&
     '(i6,1p,e13.4,'' ev gamma'')') ik,egkr
   lqx=0
   if (mfd.eq.13) go to 150
   call findf(matd,mfd,mtd,nin)
   call contio(nin,0,0,b,nb,nw)
   call gety2(e,enxt,idis,x,nin,b)
   if (mth.eq.102) then
      q=c2h
      if (nqa.gt.0) then
         do i=1,nqa
            if (mta(i).eq.mth) then
               q=qa(i)
               if (q.ge.qtest) lqx=lqs(i)
            endif
         enddo
      endif
      call capdam(e,damn,q,za,awr,mth)
      call disgam(e,egam,edam,z,awr)
      ipx=2
      irx=1
   endif
   if (enxt.gt.thresh) thresh=enxt

   !--loop over all energies in grid
  150 continue
   if (ik.gt.1) go to 160
   nmt=0
   if (npk.lt.3) go to 160
   mty=mtx
   if (mty.eq.3) mty=1
   if (mty.eq.4) mty=51
   if (mty.eq.18.and.mt19.eq.1) mty=19
   call indx(npk,mtp,mt19,mty,imt,nmt)
  160 continue
   i=0
  190 continue
   i=i+1
   call finda(i,c,npkk,iold,bufo,nbuf)
   e=sigfig(c(1),9,0)
   if (lqm) then
      cbq(1:nqc)=c(1:nqc)
      sgq=0
   endif
   if (e.lt.elow*(1-small).or.e.gt.ehigh*(1+small)) go to 180
   call gety1(e,enext,jdis,y,nscr,scr)
   x=zero
   if (mfd.eq.3) then
      call gety2(e,enext,idis,x,nin,b)
      if (x.eq.zero) go to 195
   endif
   ! model and photon production for the selection of nodes: the
   ! cross section of this pass is that of the reaction (File 12) or
   ! the photon production cross section itself (File 13); the pass
   ! of mt2 for the mt3 photons subtracts (DLA, IAEA, 23 Dec 2026)
   if (lqm) then
      if (mfd.eq.3) then
         sgq=x
         dtq(1)=x*y
         if (mtd.eq.2) dtq(1)=-x*y
      else
         sgq=y
         dtq(1)=y
      endif
   endif
   if (lqx.ne.0) call terpa(q,e,enx,idx,qbar(lqx),ipx,irx)
   egk=egkr
   if (lp.eq.2) egk=egkr+e*afact
   ebar=egk
   dame=0
   if (ik.eq.1) c(npkk)=0
   if (egkr.eq.zero)&
     call gambar(e,ebar,egam,edam,nendf,matd,mtx,d,nwd)
   if (mfd.eq.13) go to 170
   if (mth.ne.102) go to 164
   ! photon recoil correction
   ! primary photons (lp=2) use the actual energy egk
   ! (DLA, IAEA, 5 Oct 2026)
   if (egkr.ne.zero) call disgam(egk,egam,edam,z,awr)
   h=egam*x*y
   hk=h
   c(npkk-1)=c(npkk-1)+x*y*ebar
   c(npkk)=c(npkk)+y*ebar
   ! the photon kicks (sk), their damage (sd) and the
   ! photon multiplicity (sy) are summed over all subsections; the
   ! capture damage is set at the last subsection (DLA, IAEA, Oct 2026)
   sk(i)=sk(i)+y*egam
   sd(i)=sd(i)+y*edam
   sy(i)=sy(i)+y
   dame=0
   if (ik.eq.nk) then
      if (idame.gt.0) then
         ! manual eq. 210-211: the capdam default (one photon with all
         ! the available energy) is replaced by the neutron kick and
         ! the photon kicks of the data, treated independently;
         ! one photon: D(neutron kick + photon kick).
         ! (the LANL code subtracted the whole capdam value, D of the
         ! sum of both kicks, and lost the neutron kick) (DLA, IAEA)
         call capdam(e,damn,q,za,awr,mth)
         en102=e*aw1fac
         if (sy(i).le.ysing) then
            dame=x*df(en102+sk(i),z,awr+1,z,awr)-damn*x
         else
            dame=x*(df(en102,z,awr+1,z,awr)+sd(i))-damn*x
         endif
      endif
      hk=hk-x*rtm*(q+e*awr*aw1fac)**2/2
      ! kkerma=2: lower limit of capture = max(LANL limit e/(a+1),
      ! e/(a+1) + photon kicks of the cascade (sk), the recoil model
      ! of mt443/444); the balance is applied in kcons2
      ! (DLA, IAEA, 18 Oct 2026)
      if (kkerma.ge.2.and.kchk.eq.1) then
         dmin0=x*e*aw1fac
         kin=max(dmin0,x*(e*aw1fac+sk(i)))
         dlt=kin-dmin0
         if (dlt.gt.zero) then
            c(2+npkt)=c(2+npkt)+dlt
            if (c(2+2*npkt).lt.c(2+npkt)) c(2+2*npkt)=c(2+npkt)
            do ii=1,nmt
               indxx=imt(ii)
               if (.not.lspec(mtp(indxx))) then
                  c(indxx+npkt)=c(indxx+npkt)+dlt
                  if (c(indxx+2*npkt).lt.c(indxx+npkt))&
                    c(indxx+2*npkt)=c(indxx+npkt)
               endif
            enddo
            ! kkerma=3: capture and nonelastic group limits
            if (ngk.gt.0) then
               kgb=3*npk-2
               c(kgb+5)=c(kgb+5)+dlt
               if (c(kgb+6).lt.c(kgb+5)) c(kgb+6)=c(kgb+5)
               c(kgb+11)=c(kgb+11)+dlt
               if (c(kgb+12).lt.c(kgb+11)) c(kgb+12)=c(kgb+11)
            endif
            nfl=nfl+1
         endif
      endif
      cfix=(e+q-e*aw1fac)*x
      h=h-cfix
      c(npkk-2)=cfix-x*c(npkk)
      eava=afact*e+q
      cerr=100*(c(npkk)-eava)/eava
   endif
   ebarp=sigfig(ebar,9,0)
   xp=sigfig(x,9,0)
   yp=sigfig(y,9,0)
   hp=sigfig(h,9,0)
   egamp=sigfig(egam,9,0)
   edamp=sigfig(edam,9,0)
   damep=sigfig(dame,9,0)
   cerr=sigfig(cerr,4,0)
   if (iprint.ne.1.or.abs(e-elist(ilist)).gt.small*e&
     .or.y.le.smin) go to 166
   if (idame.eq.0) then
      write(nsyso,'(1x,1p,8e14.4)') e,ebarp,xp,yp,hp
   else
      write(nsyso,'(1x,1p,8e14.4)')&
        e,ebarp,egamp,edamp,xp,yp,hp,damep
   endif
   if (ik.eq.nk) write(nsyso,&
     '(1x,1p,e14.4,0p,f10.1,'' pc'')') e,cerr
   go to 166
   ! other mf12 reactions
  164 continue
   if (mtd.ne.2.and.mtd.ne.460) h=-y*x*ebar
   if (mtd.eq.2) h=y*x*ebar
   c(npkk-1)=c(npkk-1)-h
   c(npkk)=c(npkk)+h
   ! (DLA, IAEA, 13 Oct 2026): photon energy and recoil kick
   ! of the mt3 photons
   ! (mt1 pass minus mt2 pass = nonelastic); kick per photon from
   ! gambar (continuum) or disgam (discrete line) (DLA, IAEA, 13 Oct 2026)
   if (mtx.eq.3.and.ebar.gt.zero) then
      kpp=egam
      if (egkr.ne.zero) call disgam(egk,kpp,edq,z,awr)
      p3(i)=p3(i)-h
      k3(i)=k3(i)-h*kpp/ebar
      ! damage of the kick and number of photons (DLA, IAEA, 18 Oct 2026)
      dpp=edam
      if (egkr.ne.zero) dpp=edq
      d3(i)=d3(i)-h*dpp/ebar
      y3(i)=y3(i)-h/ebar
   endif
  166 continue
   hx=h
   c(2)=c(2)+h
   ! kkerma=3: photon energy removed from the balance of the group
   ! of this reaction and of the nonelastic group.  mtx is the mt of
   ! the photon section (mth is changed by the reading of the pendf);
   ! the mt3 photons are computed as the mt1 pass minus the mt2 pass,
   ! both counted (DLA, IAEA, 2 Nov 2026)
   if (ngk.gt.0.and.mtx.ne.2) then
      kgb=3*npk-2
      kg=kgrp(mtx)
      if (kg.gt.0) c(kgb+3*kg-2)=c(kgb+3*kg-2)+h
      c(kgb+10)=c(kgb+10)+h
      if (h.ne.zero) then
         if (kg.gt.0) lgph(kg)=.true.
         if (mtx.eq.3) lgph(4)=.true.
         if (kg.gt.0) c(kgb+14+kg)=c(kgb+14+kg)-h
         if (mtx.eq.3) c(kgb+18)=c(kgb+18)-h
      endif
   endif
   if (nmt.gt.0) then
      do ii=1,nmt
         indxx=imt(ii)
         if (ldamp(mtp(indxx))) c(indxx)=c(indxx)+dame
         if (.not.lspec(mtp(indxx))) c(indxx)=c(indxx)+h
         if (mtp(indxx).eq.442) c(indxx)=c(indxx)-h
         if (mtp(indxx).eq.443.and.mth.eq.102) c(indxx)=c(indxx)+hk
         if (kkerma.eq.1.and.mtp(indxx).eq.443.and.mth.eq.102) then
            c(mt402)=c(mt402)+hk
            c(mt301)=c(mt301)+hk
         endif
      enddo
   endif
   if (iprint.eq.0.or.e.ne.elist(ilist)) go to 180
   if (mth.eq.102) go to 180
   if (ik.lt.nk.and.y.lt.smin) go to 180
   if (nk.eq.1.and.y.lt.smin) go to 180
   test=-1
   test=test/10000
   if (nk.gt.1.and.ik.eq.nk.and.c(npkk).gt.test) go to 180
   ebarp=sigfig(ebar,9,0)
   xp=sigfig(x,9,0)
   yp=sigfig(y,9,0)
   hxp=sigfig(hx,9,0)
   hp=sigfig(h,9,0)
   write(nsyso,'(1x,1p,8e14.4)') e,ebarp,xp,yp,-hxp,hp
   if (ik.eq.nk.and.nk.gt.1) then
      subtot=-c(npkk)
      subtot=sigfig(subtot,9,0)
      write(nsyso,'(48x,''subtot   '',1p,e14.4)') subtot
   endif
   go to 180
   ! mf13 reactions
  170 continue
   h=-y*ebar
   c(npkk-1)=c(npkk-1)-h
   c(npkk)=c(npkk)+h
   ! (DLA, IAEA, 13 Oct 2026): mf13/mt3 photons, as for mf12
   ! (DLA, IAEA, 13 Oct 2026)
   if (mtx.eq.3.and.ebar.gt.zero) then
      kpp=egam
      if (egkr.ne.zero) call disgam(egk,kpp,edq,z,awr)
      p3(i)=p3(i)-h
      k3(i)=k3(i)-h*kpp/ebar
      ! damage of the kick and number of photons (DLA, IAEA, 18 Oct 2026)
      dpp=edam
      if (egkr.ne.zero) dpp=edq
      d3(i)=d3(i)-h*dpp/ebar
      y3(i)=y3(i)-h/ebar
   endif
   hx=h
   c(2)=c(2)+h
   ! kkerma=3: photon energy removed from the balance of the group
   ! of this reaction and of the nonelastic group.  mtx is the mt of
   ! the photon section (mth is changed by the reading of the pendf);
   ! the mt3 photons are computed as the mt1 pass minus the mt2 pass,
   ! both counted (DLA, IAEA, 2 Nov 2026)
   if (ngk.gt.0.and.mtx.ne.2) then
      kgb=3*npk-2
      kg=kgrp(mtx)
      if (kg.gt.0) c(kgb+3*kg-2)=c(kgb+3*kg-2)+h
      c(kgb+10)=c(kgb+10)+h
      if (h.ne.zero) then
         if (kg.gt.0) lgph(kg)=.true.
         if (mtx.eq.3) lgph(4)=.true.
         if (kg.gt.0) c(kgb+14+kg)=c(kgb+14+kg)-h
         if (mtx.eq.3) c(kgb+18)=c(kgb+18)-h
      endif
   endif
   if (nmt.gt.0) then
      do ii=1,nmt
         indxx=imt(ii)
         if (.not.lspec(mtp(indxx))) c(indxx)=c(indxx)+h
         if (mtp(indxx).eq.442) c(indxx)=c(indxx)-h
      enddo
   endif
   if (iprint.eq.0.or.abs(e-elist(ilist)).gt.small*e) go to 180
   if (ik.lt.nk.and.y.lt.smin) go to 180
   if (nk.eq.1.and.y.lt.smin) go to 180
   test=-1
   test=test/10000
   if (nk.gt.1.and.ik.eq.nk.and.c(npkk).gt.test) go to 180
   ebarp=sigfig(ebar,9,0)
   yp=sigfig(y,9,0)
   hxp=sigfig(hx,9,0)
   hp=sigfig(h,9,0)
   write(nsyso,'(1x,1p,8e14.4)') e,ebarp,yp,-hxp,hp
   if (ik.eq.nk.and.nk.gt.1) then
      subtot=-c(npkk)
      subtot=sigfig(subtot,9,0)
      write(nsyso,'(48x,''subtot   '',1p,e14.4)') subtot
   endif
  180 continue
  195 continue
   if (lqm) call qacc(i,c,sgq)
   it=i
   if (i.eq.ne) it=-it
   call loada(it,c,npkk,inew,bufn,nbuf)
   if (abs(e-elist(ilist)).lt.small*e) ilist=ilist+1
   if (i.lt.ne) go to 190
   ! the table of this subsection is read to its end: the next record
   ! of the tape must be the next table or the end of the section.
   ! The loop above reads the last pages of a table only when a node
   ! of the grid lies there, inside the range where the photons are
   ! given; that is so with the grid of the tape, not with the few
   ! nodes of the second pass of the common grid (hpas2)
   ! (DLA, IAEA, 23 Dec 2026)
   e=big
   call gety1(e,enxt,jdis,y,nscr,scr)

   !--loop over all subsections and reactions.
   isave=iold
   iold=inew
   inew=isave
   if (ik.lt.nk) go to 130
   if (mfd.eq.13) go to 105
   if (mtx.eq.3.and.mtd.eq.1) go to 200
   go to 105
  200 continue
   mtd=2
   call findf(matd,mfx,mtx,nscr)
   call contio(nscr,0,0,scr,nb,nw)
   go to 110
  210 continue
   call mess('gheat','no file 12 for this material.',' ')
   call findf(matd,13,0,nscr)

   !--finished with present file.
  220 continue
   if (mfd.eq.13) go to 250
   mfd=13
   mtd=0
   go to 105
  250 continue

   !--(DLA, IAEA, 13 Oct 2026): capture (mt102)
   !--without its
   !--own photon data (no mf12/mf13/mt102, no photons in mf6/mt102)
   !--when the photons are given lumped in mt3 (mf12 or mf13).
   ! gheat subtracts the mt3 photon energy only from mt301 (and 303,
   ! 442), so the capture kerma 402 (and 401) kept e+q, as if the
   ! capture photons were deposited locally, and the partial kermas
   ! did not add up to mt301 (purr probability tables then give large
   ! negative heating in the bins with little capture).  The mt3 photon
   ! energy p3 is now attributed to the partial kermas:
   !  - below the first inelastic threshold (mt4 or mt51-91) mt3 is
   !    capture (plus small charged-particle channels): all of p3 goes
   !    to capture, 402 = sigma102*(e+q) - p3 (energy balance; an excess
   !    of photon energy of the evaluation stays with capture);
   !  - above it capture receives sigma102*eg, the photon energy of one
   !    capture: eg = ea/(1+r), ea = e+q-e/(a+1), r = recoil kick per eV
   !    of photon energy of the mt3 spectrum (k3/p3; one photon,
   !    ea*rtm/2, if not available), so that 402 is the capture recoil
   !    e/(a+1) + eg*r; the rest of p3 goes to the inelastic kerma 304
   !    up to the first endothermic threshold of the other nonelastic
   !    reactions (mt5, 11, 16-49, 103-200); above it the rest is not
   !    attributed (it may belong to (n,2n), (n,p), ...) and stays in
   !    mt301 and 303 only, as before.
   ! mt301, 303, 442 are not changed.  Not applied with kkerma=1 (402
   ! replaced by the kinematic limits).
   ! 18 Oct 2026: the mt3 photons attributed to capture (all of them
   ! below eth3, the fraction pc3/p3 above it) also give the capture
   ! recoil, as the mt102 photons do (manual eq. 210-211): damage
   ! D(e/(a+1)) + sum of the damage of the photon kicks (one photon:
   ! D(e/(a+1) + kick)) replaces the capdam default (one photon with
   ! all the energy), in all kkerma modes; with kkerma=2 the lower
   ! limit of capture (402, 401, 301) is max(e/(a+1), e/(a+1) + photon
   ! kicks).  Before, below eth3 the balance could leave 402 near 0 and
   ! below the damage (JENDL-5 Mo-95: 8e-5 vs 2.7e5 eV-b at 1e-5 eV)
   ! (DLA, IAEA, 18 Oct 2026)
   ! kkerma=2 with mt3 photons and photons of mt102 given:
   ! the mt3 photons are nonelastic photons other than capture and
   ! fission (given in mt102, mt18); below eth4 they can only come from
   ! mt4/51-91 and are removed from the inelastic kerma 304; above eth4
   ! they stay in mt301 and 303 only, and the kkerma=2 consistency of
   ! hout distributes them among the partial kermas.  The fission mt's
   ! (18-21, 38; own photons) are not used for eth4
   ! (DLA, IAEA, 14 Oct 2026)
   if (has3.and..not.has102.and.i6p.gt.0) then
      do i=1,i6p
         if (mt6yp(i).eq.102) has102=.true.
      enddo
   endif
   ip402=0
   ip401=0
   ip304=0
   do i=3,npk
      if (mtp(i).eq.402) ip402=i
      if (mtp(i).eq.401) ip401=i
      if (mtp(i).eq.304) ip304=i
   enddo
   l26=has3.and..not.has102.and.kkerma.ne.1.and.&
     ip402+ip401+ip304.gt.0
   l27=has3.and.has102.and.kkerma.ge.2.and.ip304.gt.0
   ! The mt3 photon energy that the rules above take from no partial
   ! kerma (above eth4; at every energy when mt102 has its photons and
   ! kkerma=0) is distributed among the nonelastic reactions without
   ! their own photon data at that energy, in proportion to their
   ! weights w = energy-balance heating above the lower kinematic limit
   ! (nheat, k9acc): partial = partial - lam*w, lam = rest/sum(w), at
   ! most 1.  No reaction goes below its lower limit; where the sum of
   ! the weights is zero, or the photons exceed it, the rest is not
   ! distributed (message).  mt301 and 303 are not changed.
   ! The kkerma>=2 rule above (mt3 photons to 304 below eth4) is used
   ! only where capture and fission have their own photon data at that
   ! energy (ENDF/B-VIII.1 Np-237 gives them up to 0.549 MeV and all
   ! the photons in mt3 above).  (DLA, IAEA, 18 Dec 2026)
   l9=nk9.gt.0.and.has3
   lc9=.false.
   if (l9.and..not.has102) then
      do i=1,n3d
         if (mt3d(i).eq.102) lc9=.true.
      enddo
   endif
   lfis9=.false.
   do i=1,n3d
      if (mt3d(i).eq.18.or.mt3d(i).eq.19) lfis9=.true.
   enddo
   n9=0
   n9u=0
   n9s=0
   f9s=0
   e9s=0
   n9f=0
   f9f=0
   e9f=0
   e9a=0
   f9m=0
   e9m=0
   n3m=0
   f3m=0
   e3m=0
   ! capture damage from the mt3 photons (all kkerma modes)
   ! (DLA, IAEA, 18 Oct 2026)
   nmt2=0
   if (npk.gt.2) call indx(npk,mtp,mt19,102,imt2,nmt2)
   l26d=.false.
   if (has3.and..not.has102.and.idame.gt.0) then
      do ii=1,nmt2
         if (ldamp(mtp(imt2(ii)))) l26d=.true.
      enddo
   endif
   if (l26.or.l27.or.l26d.or.l9) then
      ! first inelastic threshold (eth3) and first endothermic
      ! threshold of the other nonelastic reactions (eth4) from the pendf
      ! (DLA, IAEA)
      ! The threshold of a section is its last node with zero cross
      ! section (ez), shaded up by less than the distance between two
      ! energies of the tape, so that e.lt.eth is true up to that node
      ! and false above it.  It was the first node above zero: a node
      ! that tolgr adds between the two has a cross section above
      ! zero and was treated as below the threshold (FENDL-3.2d Mo-95:
      ! mt4 zero at 206.3 keV, next node of the tape 250 keV; mt402
      ! up to 3.45 % at the four nodes added between them).  Nothing
      ! changes on the nodes of the tape: none lies between the two.
      ! A section that starts above zero keeps its first energy.
      ! (DLA, IAEA, 25 Dec 2026)
      eth3=big
      eth4=big
      enx3=big
      call findf(matd,3,1,nin)
      do
         call contio(nin,0,0,b,nb,nw)
         if (mfh.ne.3) exit
         if (mth.eq.0) cycle
         if (mth.gt.200) exit
         if (mth.eq.4.or.mth.eq.5.or.mth.eq.11.or.&
           (mth.ge.16.and.mth.le.91).or.mth.ge.103) then
            et=big
            ez=-1
            e=0
            call gety1(e,enxt,idis,x,nin,b)
            if (x.gt.zero) et=e
            do while (et.ge.big.and.enxt.lt.big)
               if (enxt.le.e) exit
               e=enxt
               call gety1(e,enxt,idis,x,nin,b)
               if (x.gt.zero) then
                  et=e
               else
                  ez=e
               endif
            enddo
            etz=et
            if (et.lt.big.and.ez.gt.zero) etz=ez*(1+ethsh)
            if (mth.eq.4.or.(mth.ge.51.and.mth.le.91)) then
               if (etz.lt.eth3) eth3=etz
            else if ((mth.ge.18.and.mth.le.21).or.mth.eq.38) then
               continue
            else if (et.gt.1) then
               if (etz.lt.eth4) eth4=etz
            endif
            ! reactions that emit a particle after a neutron: below
            ! the lowest of their thresholds every level that can be
            ! excited is bound (kcons3) (DLA, IAEA, 25 Dec 2026)
            if (mth.eq.11.or.mth.eq.16.or.mth.eq.17.or.&
              (mth.ge.22.and.mth.le.25).or.&
              (mth.ge.28.and.mth.le.30).or.&
              (mth.ge.32.and.mth.le.37).or.&
              mth.eq.41.or.mth.eq.42.or.mth.eq.44.or.mth.eq.45) then
               if (etz.lt.enx3) enx3=etz
            endif
         endif
         call tosend(nin,0,0,b)
      enddo
      if (enx3.ge.big) enx3=0
      ! capture cross section and q value (DLA, IAEA)
      if (l26.or.l26d.or.lc9) then
         call findf(matd,3,102,nin)
         call contio(nin,0,0,b,nb,nw)
         e=0
         call gety1(e,enxt,idis,x3c,nin,b)
         q3c=b(2)
         ! capdam initialisation for mt102 (DLA, IAEA, 18 Oct 2026)
         e0=0
         if (l26d) call capdam(e0,damn,q3c,za,awr,102)
      endif
      n3c=0
      do i=1,ne
         call finda(i,c,npkk,iold,bufo,nbuf)
         e=c(1)
         x3c=0
         if (l26.or.l26d.or.lc9) call gety1(e,enxt,idis,x3c,nin,b)
         ! mt3 photon energy not taken from any partial kerma
         ! (DLA, IAEA, 18 Dec 2026)
         rem9=p3(i)
         ! mt3 photons to 304 below eth4 (DLA, IAEA, 14 Oct 2026)
         ! only where capture and fission have their own photon data at
         ! this energy; elsewhere they are distributed
         ! (DLA, IAEA, 18 Dec 2026)
         l27e=l27.and.e.lt.eth4
         if (l27e.and.nk9.gt.0) then
            if (.not.ownph(102,e)) l27e=.false.
            if (lfis9.and..not.ownph(18,e)) l27e=.false.
         endif
         if (l27e.and.p3(i).ne.zero) then
            c(ip304)=c(ip304)-p3(i)
            n3c=n3c+1
            rem9=0
         endif
         if ((l26.or.l26d.or.lc9).and.x3c.gt.zero.and.p3(i).ne.zero) then
            if (e.lt.eth3) then
               pc3=p3(i)
            else
               ea3=e+q3c-e*aw1fac
               rr3=ea3*rtm/2
               if (p3(i).gt.zero.and.k3(i).gt.zero) rr3=k3(i)/p3(i)
               eg3=ea3/(1+rr3)
               pc3=min(x3c*eg3,p3(i))
            endif
            ! capture share out of the rest (DLA, IAEA, 18 Dec 2026)
            rem9=p3(i)-pc3
            if (l26.and.ip304.gt.0.and.e.lt.eth4) rem9=0
            if (l26) then
               rm3=p3(i)-pc3
               if (ip402.gt.0) c(ip402)=c(ip402)-pc3
               if (ip401.gt.0) c(ip401)=c(ip401)-pc3
               if (ip304.gt.0.and.e.lt.eth4) c(ip304)=c(ip304)-rm3
               n3c=n3c+1
            endif
            ! kicks, damage and number of the capture photons (fraction
            ! pc3/p3 of the mt3 photons, same spectrum)
            ! (DLA, IAEA, 18 Oct 2026)
            fr3=0
            if (p3(i).gt.zero) fr3=max(zero,min(pc3/p3(i),1.0_kr))
            ks3=max(zero,fr3*k3(i))
            ds3=max(zero,fr3*d3(i))
            ys3=max(zero,fr3*y3(i))
            en102=e*aw1fac
            if (l26d) then
               call capdam(e,damn,q3c,za,awr,102)
               if (ys3.le.ysing*x3c) then
                  dc3=x3c*df(en102+ks3/x3c,z,awr+1,z,awr)
               else
                  dc3=x3c*df(en102,z,awr+1,z,awr)+ds3
               endif
               dc3=dc3-x3c*damn
               do ii=1,nmt2
                  indxx=imt2(ii)
                  if (ldamp(mtp(indxx))) c(indxx)=c(indxx)+dc3
               enddo
               ndm=ndm+1
            endif
            ! kkerma=2: lower limit of capture
            ! max(LANL e/(a+1), e/(a+1) + kicks) (DLA, IAEA, 18 Oct 2026)
            if (l26.and.kkerma.ge.2.and.kchk.eq.1.and.ip402.gt.0) then
               dmin0=x3c*en102
               kin=max(dmin0,x3c*en102+ks3)
               dlt=max(c(ip402+npkt),kin)-c(ip402+npkt)
               if (dlt.gt.zero) then
                  c(ip402+npkt)=c(ip402+npkt)+dlt
                  if (c(ip402+2*npkt).lt.c(ip402+npkt))&
                    c(ip402+2*npkt)=c(ip402+npkt)
                  if (ip401.gt.0) then
                     c(ip401+npkt)=c(ip401+npkt)+dlt
                     if (c(ip401+2*npkt).lt.c(ip401+npkt))&
                       c(ip401+2*npkt)=c(ip401+npkt)
                  endif
                  c(2+npkt)=c(2+npkt)+dlt
                  if (c(2+2*npkt).lt.c(2+npkt)) c(2+2*npkt)=c(2+npkt)
                  ! kkerma=3: capture and nonelastic group limits
                  ! (DLA, IAEA, 2 Nov 2026)
                  if (ngk.gt.0) then
                     kgb=3*npk-2
                     c(kgb+5)=c(kgb+5)+dlt
                     if (c(kgb+6).lt.c(kgb+5)) c(kgb+6)=c(kgb+5)
                     c(kgb+11)=c(kgb+11)+dlt
                     if (c(kgb+12).lt.c(kgb+11)) c(kgb+12)=c(kgb+11)
                  endif
                  nfl=nfl+1
               endif
            endif
            ! Below the first inelastic threshold all the mt3 photons
            ! were given to capture (pc3=p3).  The part that capture
            ! cannot have emitted - its energy balance below its lower
            ! limit, the recoil of the neutron and of the photon kicks
            ! - stayed in the total balance, which fell to the sum of
            ! the lower limits: the other reactions open there
            ! (exothermic (n,p), (n,a)) counted in mt301 with their
            ! lower limit although the rule had left them no photons.
            ! FENDL-3.2d Mo-95: the multiplicity of mf12 mt3 is that of
            ! the capture cascade, 9.15 MeV per nonelastic reaction,
            ! also for (n,a) with e+q = 6.39 MeV; in mt301 the (n,a)
            ! reaction had 0.27 MeV per reaction (recoil of Zr-92).
            ! That part is put back in the total (and in mt303, mt401
            ! and the groups of kkerma=3): mt301 = elastic + capture at
            ! its limit + the balance of the other reactions.  Nothing
            ! changes where capture is the only reaction open.
            ! Not in a file whose mt3 photons cover fission: there the
            ! photons that capture cannot have emitted are those of
            ! fission, really emitted, and the balance of the total is
            ! right (protection: the fissile files with photons lumped
            ! in mt3 of FENDL-3.2d, ENDF/B-VIII.1 and JEFF-4.0 give
            ! the capture photons apart).  (DLA, IAEA, 25 Dec 2026)
            if (l26.and.kkerma.ge.2.and.kchk.eq.1.and.ip402.gt.0.and.&
              e.lt.eth3.and..not.lfis9) then
               df3=c(ip402+npkt)-c(ip402)
               ! only where it changes mt301: if the total with that
               ! part is not above its lower limit (capture is the
               ! only reaction with energy above its own), mt301 is
               ! the sum of the lower limits either way (kcons2) and
               ! the records are left as they are
               if (df3.gt.zero.and.&
                 c(2)+df3-c(2+npkt).gt.tol3m*abs(c(2+npkt))) then
                  c(2)=c(2)+df3
                  if (mt303.gt.0) c(mt303)=c(mt303)+df3
                  if (ip401.gt.0) c(ip401)=c(ip401)+df3
                  if (ngk.gt.0) then
                     kgb=3*npk-2
                     c(kgb+4)=c(kgb+4)+df3
                     c(kgb+10)=c(kgb+10)+df3
                  endif
                  n3m=n3m+1
                  if (p3(i).gt.zero) then
                     if (df3/p3(i).gt.f3m) then
                        f3m=df3/p3(i)
                        e3m=e
                     endif
                  endif
               endif
            endif
         endif
         ! rest of the mt3 photons distributed among the nonelastic
         ! reactions without photon data (DLA, IAEA, 18 Dec 2026)
         if (l9.and.rem9.gt.zero) then
            w9t=c(kw9+1)
            lft9=rem9
            if (w9t.gt.zero) then
               ! two steps: first the photon energy that every
               ! reaction must emit (a9t, its energy balance above its
               ! upper kinematic limit), then the rest with one factor
               ! on the free part of the weights.  One factor on the
               ! whole weight left the reactions with fixed photon
               ! energy (levels, mt91, (n,2n)) above their own upper
               ! limit wherever the photons did not suffice for all
               ! (FENDL-3.2d Mo-92 at 14 MeV: 3.7 MeV per inelastic
               ! continuum reaction deposited locally, limit 0.18) and
               ! took those photons from the reactions with charged
               ! particles.  Photons below the fixed part: shared in
               ! proportion to it, with a message (the evaluation gives
               ! fewer photons than the kinematics requires).
               ! (DLA, IAEA, 24 Dec 2026)
               ! Fission with MF1/MT458: its prompt photon energy
               ! (b9t = EGP x cross section, k9acc) is given in a
               ! second step, after the part fixed by the kinematics
               ! and before the free part.  Where the photons do not
               ! reach it fission keeps the rest (message): in the
               ! same step as the levels the lack would be shared with
               ! them and with capture, whose photon energy is exact
               ! (six actinides with the photons of fission given
               ! apart: fission photons of the file 0.78 to 1.08 of
               ! EGP).  (DLA, IAEA, 24 Dec 2026)
               a9t=0
               if (na9.gt.0) a9t=min(c(ka9+1),w9t)
               b9t=0
               if (nb9.gt.0) b9t=min(c(kb9+1),w9t-a9t)
               fb9=1
               if (rem9.ge.w9t) then
                  fa9=1
                  ff9=1
               else if (rem9.ge.a9t+b9t) then
                  fa9=1
                  ff9=(rem9-a9t-b9t)/(w9t-a9t-b9t)
               else if (rem9.ge.a9t) then
                  fa9=1
                  fb9=(rem9-a9t)/b9t
                  ff9=0
                  if (1-fb9.gt.tol9) then
                     n9f=n9f+1
                     if (1-fb9.gt.f9f) then
                        f9f=1-fb9
                        e9f=e
                     endif
                  endif
               else
                  fa9=rem9/a9t
                  fb9=0
                  ff9=0
                  if (1-fa9.gt.tol9) then
                     n9s=n9s+1
                     if (1-fa9.gt.f9s) then
                        f9s=1-fa9
                        e9s=e
                     endif
                  endif
               endif
               do ii=3,npk
                  if (lspec(mtp(ii)).or.mtp(ii).eq.303) cycle
                  if (c(kw9+ii-1).gt.zero) then
                     a9=0
                     if (na9.gt.0) a9=min(c(ka9+ii-1),c(kw9+ii-1))
                     b9=0
                     if (nb9.gt.0) b9=min(c(kb9+ii-1),c(kw9+ii-1)-a9)
                     c(ii)=c(ii)-fa9*a9-fb9*b9&
                       -ff9*(c(kw9+ii-1)-a9-b9)
                  endif
               enddo
               lft9=rem9-fa9*a9t-fb9*b9t-ff9*(w9t-a9t-b9t)
               n9=n9+1
               if (n9.eq.1) e9a=e
            endif
            if (lft9.gt.tol9*p3(i)) then
               n9u=n9u+1
               if (lft9.gt.f9m*p3(i)) then
                  f9m=lft9/p3(i)
                  e9m=e
               endif
            endif
         endif
         it=i
         if (i.eq.ne) it=-it
         call loada(it,c,npkk,inew,bufn,nbuf)
      enddo
      isave=iold
      iold=inew
      inew=isave
      if (l9.and.n9.gt.0) then
         write(strng1,'(''mt3 photons distributed among the nonelastic'',&
           &'' reactions'')')
         write(strng2,'(''without photon data from'',1p,e10.3,&
           &'' ev ('',i7,'' energies)'')') e9a,n9
         call mess('gheat',strng1,strng2)
      endif
      if (l9.and.n9s.gt.0) then
         write(strng1,'(''mt3 photons below the fixed part at'',i7,&
           &'' energies'')') n9s
         write(strng2,'(''of the reactions: up to'',f6.1,&
           &'' % short at'',1p,e10.3,'' ev'')') 100*f9s,e9s
         call mess('gheat',strng1,strng2)
      endif
      if (l9.and.n9f.gt.0) then
         write(strng1,'(''mt3 photons do not cover egp of mt458 at'',&
           &i7,'' energies'')') n9f
         write(strng2,'(''fission keeps the rest: up to'',f6.1,&
           &'' % short at'',1p,e10.3,'' ev'')') 100*f9f,e9f
         call mess('gheat',strng1,strng2)
      endif
      if (l9.and.n9u.gt.0) then
         write(strng1,'(''mt3 photons above what these reactions can'',&
           &'' give at'',i7,'' energies'')') n9u
         write(strng2,'(''not distributed: up to'',f6.1,&
           &'' % of them at'',1p,e10.3,'' ev'')') 100*f9m,e9m
         call mess('gheat',strng1,strng2)
      endif
      ! message: thresholds eth3 (all mt3 photons to capture below it)
      ! and eth4 (rest of the mt3 photons to 304 below it) (DLA, IAEA)
      en3=eth3
      if (en3.ge.big) en3=0
      en4=eth4
      if (en4.ge.big) en4=0
      if (l26) then
         write(strng1,&
           '(''mt102 has no photons: mt3 photons to capture'')')
         write(strng2,'(''thresholds'',1p,e10.3,'' /'',e10.3,'' ev'')')&
           en3,en4
      else
         write(strng1,&
           '(''kkerma=2: mt3 photons to mt304 below'',1p,e10.3,'' ev'')')&
           en4
         write(strng2,&
           '(''(other nonelastic photons; mt102 photons given)'')')
      endif
      if (l26.or.l27) call mess('gheat',strng1,strng2)
      if (l26d) then
         write(strng1,'(''capture damage from the mt3 photon kicks'')')
         write(strng2,'(''at'',i8,'' energies'')') ndm
         call mess('gheat',strng1,strng2)
      endif
   endif
   ! mt3 photons that capture cannot have emitted (DLA, IAEA, 25 Dec 2026)
   if (n3m.gt.0) then
      write(strng1,'(''mt3 photons above what capture can emit at'',&
        &i7,'' en.'')') n3m
      write(strng2,'(''not charged to the others: up to'',1p,e9.2,&
        &'' at'',e10.3,'' ev'')') f3m,e3m
      call mess('gheat',strng1,strng2)
   endif
   ! kkerma=2 lower limit of capture with the photon kicks
   ! (DLA, IAEA, 18 Oct 2026)
   if (nfl.gt.0) then
      write(strng1,&
        '(''kkerma=2: capture limit e/(a+1)+photon kicks'')')
      write(strng2,'(''raised at'',i8,'' energies'')') nfl
      call mess('gheat',strng1,strng2)
   endif

   if (lprk.ne.1) go to 300
   if (mt303.eq.0) go to 300

   !--print kinematic test for total photon production
   ilist=1
   write(nsyso,'(/'' photon energy production check''/&
     &14x,''e'',6x,''ev-barns'',11x,''min'',11x,''max'')')
   do i=1,ne
      call finda(i,c,npkk,iold,bufo,nbuf)
      e=sigfig(c(1),9,0)
      if (abs(e-elist(ilist)).le.small*e) then
         ilist=ilist+1
         elo=c(npkk-1)+c(mt303)-c(mt303+2*npkt)+c(npkk-2)
         ehi=c(npkk-1)+c(mt303)-c(mt303+npkt)+c(npkk-2)
         jerr=0
         if (c(npkk-1).gt.ehi+ehi/10) jerr=+1
         if (c(npkk-1).lt.elo-elo/10) jerr=-1
         if (jerr.eq.0) write(nsyso,'(1x,1p,8e14.4)')&
           e,c(npkk-1),elo,ehi
         if (jerr.gt.0) write(nsyso,'(1x,1p,4e14.4,''   ++++'')')&
           e,c(npkk-1),elo,ehi
         if (jerr.lt.0) write(nsyso,'(1x,1p,4e14.4,''   ----'')')&
           e,c(npkk-1),elo,ehi
      endif
   enddo
  300 continue
   deallocate(d)
   deallocate(b)
   deallocate(scr)
   deallocate(bufn)
   deallocate(bufo)
   deallocate(sk,sd,sy)
   deallocate(p3,k3)
   deallocate(d3,y3)
   return
   end subroutine gheat

   subroutine gambar(e,ebar,esqb,esqd,nin,matd,mtd,a,nwamax)
   !-------------------------------------------------------------------
   ! Calculate ebar for continuous spectra and the photon
   ! recoil correction for capture.
   ! The recoil kick (esqb) and its damage (esqd) are also computed for
   ! the photons lumped in mt3 (mtd=3), used for capture when mt102 has
   ! no photons (DLA, IAEA, 18 Oct 2026)
   !-------------------------------------------------------------------
   use util ! provides error
   use endf ! provides endf routines and variables
   ! externals
   integer::nin,matd,mtd,nwamax
   real(kr)::e,ebar,esqb,esqd,a(*)
   ! internals
   integer::nb,nw,mfd,l,iz,lf,iend,j,il
   integer::jstart,jend,istart,ilo,ihi,nnt,ne,nne,inn,nbt
   real(kr)::z,awr,elo,ehi,flo,fhi,glo,ghi,hlo,hhi,sen
   real(kr)::al,bl,ah,bh,w,ul,uh,vl,vh,ax,dx,esq
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::up=1.000001e0_kr
   real(kr),parameter::zero=0
   save lf,z,awr
   save jstart,jend,istart,ilo,ihi,nnt,ne,nne,inn,nbt
   save elo,ehi,flo,fhi,glo,ghi,hlo,hhi

   !--initialize if e=0.
   if (e.gt.zero) go to 110
   mfd=15
   call findf(matd,mfd,mtd,nin)
   l=1
   call contio(nin,0,0,a(l),nb,nw)
   iz=nint(c1h/1000)
   z=iz
   awr=c2h
   call tab1io(nin,0,0,a(l),nb,nw)
   l=l+nw
   do while (nb.ne.0)
      if (l.gt.nwamax) call error('gambar',&
        'storage exceeded in a.',' ')
      call moreio(nin,0,0,a(l),nb,nw)
      l=l+nw
   enddo
   lf=1

   !--read in first incident energy point.
   l=1
   call tab2io(nin,0,0,a(l),nb,nw)
   ne=nint(a(l+5))
   nnt=l+6
   nbt=nint(a(nnt))
   ! the law of the file is used, as groupr and acer; it was replaced by
   ! 2 (Ni-61, Ni-62, Ni-64, histogram: photon energy 10 percent above
   ! or 6 percent below E+Q between the table energies)
   ! (DLA, IAEA, 29 Dec 2026)
   inn=nint(a(nnt+1))
   if (inn.ne.1) inn=2
   istart=l+nw
   l=istart
   call tab1io(nin,0,0,a(l),nb,nw)
   l=l+nw
   do while (nb.ne.0)
      if (l.gt.nwamax) call error('gambar',&
        'storage exceeded in a.',' ')
      call moreio(nin,0,0,a(l),nb,nw)
      l=l+nw
   enddo
   iend=l-1
   jstart=iend+1
   jend=0
   ehi=a(istart+1)
   elo=ehi
   nne=1
   ilo=0
   ihi=0
   fhi=0
   ghi=0
   hhi=0
   return

   !--normal entry.  is desired energy in current panel.
  110 continue
   if (e.lt.ehi*(1-small)) go to 140
   if (nne.eq.1) go to 130
   if (nne.eq.ne) go to 160

   !--no.  slide high energy data into low energy positions.
  120 continue
   j=-1
   do il=jstart,jend
      j=j+1
      a(j+istart)=a(il)
   enddo
   iend=istart+j
   jstart=iend+1
   elo=ehi
   flo=fhi
   if (mtd.eq.102.or.mtd.eq.3) glo=ghi
   if (mtd.eq.102.or.mtd.eq.3) hlo=hhi
   ilo=ihi

   !--read new high energy data record.
  130 continue
   if (nne.eq.ne)&
     call error('gambar','requested energy gt highest given.',' ')
   l=jstart
   call tab1io(nin,0,0,a(l),nb,nw)
   l=l+nw
   do while (nb.ne.0)
      if (l.gt.nwamax) call error('gambar',&
        'storage exceeded in a.',' ')
      call moreio(nin,0,0,a(l),nb,nw)
      l=l+nw
   enddo
   jend=l-1
   nne=nne+1
   ihi=0
   ehi=a(jstart+1)
   if (ehi.lt.e*(1-small).and.nne.lt.ne) go to 120

   !--integrate at high and low energies.
   if (ilo.le.0) then
      call tabbar(flo,a(istart),lf)
      if (mtd.eq.102.or.mtd.eq.3) call tabsqr(glo,hlo,a(istart),lf,z,awr)
   endif
   call tabbar(fhi,a(jstart),lf)
   if (mtd.eq.102.or.mtd.eq.3) call tabsqr(ghi,hhi,a(jstart),lf,z,awr)
   ihi=1

   !--yes.  interpolate for mean energy.
  140 continue
   if (nne.eq.1) go to 150
   if (nne.gt.nbt) then
      nnt=nnt+2
      nbt=nint(a(nnt))
      inn=nint(a(nnt+1))
      if (inn.ne.1) inn=2
   endif
   if (elo.eq.ehi) then
       elo=sigfig(elo,7,-1)
       ehi=sigfig(ehi,7,+1)
   endif
   call terp1(elo,flo,ehi,fhi,e,sen,inn)
   ! modified (DLA, IAEA)
   if (mtd.eq.102.or.mtd.eq.3) then
      call terp1(elo,glo,ehi,ghi,e,esqb,inn)
      call terp1(elo,hlo,ehi,hhi,e,esqd,inn)
   else
     esqb=0
     esqd=0
   endif
   ebar=sen
   ! unit base between the two tables, as groupr and the Monte Carlo
   ! codes: means of the reduced energy u=(E'-a)/(b-a) and of u**2 of
   ! each table, range of E' interpolated to e.  A table narrower than
   ! 1e-3 of the next one (threshold placeholder) takes the shape of
   ! the next one.  The straight line between the mean energies was
   ! used (DLA, IAEA, 29 Dec 2026)
   if (inn.ne.1.and.ehi.gt.elo) then
      il=istart+6+2*nint(a(istart+4))
      al=a(il)
      bl=a(il+2*nint(a(istart+5))-2)
      il=jstart+6+2*nint(a(jstart+4))
      ah=a(il)
      bh=a(il+2*nint(a(jstart+5))-2)
      if (bh.gt.ah.and.flo.gt.zero.and.fhi.gt.zero) then
         w=(e-elo)/(ehi-elo)
         uh=(fhi-ah)/(bh-ah)
         ul=uh
         if (bl-al.ge.1.e-3_kr*(bh-ah)) ul=(flo-al)/(bl-al)
         ax=(1-w)*al+w*ah
         dx=(1-w)*bl+w*bh-ax
         if (ul.ge.zero.and.ul.le.1.and.uh.ge.zero.and.uh.le.1) then
            ebar=ax+dx*((1-w)*ul+w*uh)
            if ((mtd.eq.102.or.mtd.eq.3).and.esqb.gt.zero) then
               vh=(2*tm*ghi-2*ah*fhi+ah*ah)/(bh-ah)**2
               vl=vh
               if (bl-al.ge.1.e-3_kr*(bh-ah))&
                 vl=(2*tm*glo-2*al*flo+al*al)/(bl-al)**2
               esq=(ax*ax+2*ax*dx*((1-w)*ul+w*uh)&
                 +dx*dx*((1-w)*vl+w*vh))/(2*tm)
               if (esq.gt.zero) then
                  esqd=esqd*esq/esqb
                  esqb=esq
               endif
            endif
         endif
      endif
   endif
   return

   !--return zero below threshold.
  150 continue
   ebar=0
   esqb=0
   esqd=0
   return

   !--return zero or fhi above table.
  160 continue
   if (inn.ne.1.and.e.ge.up*ehi) then
      ebar=0
      esqb=0
      esqd=0
   else
      ebar=fhi
      esqb=ghi
      esqd=hhi
   endif
   return
   end subroutine gambar

   subroutine tabsqr(g,h,a,law,z,awr)
   !-------------------------------------------------------------------
   ! Compute average of photon recoil energy from capture and
   ! corresponding damage energy for a tabulated section of File 15.
   !-------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::law
   real(kr)::g,h,a(*),z,awr
   ! internals
   integer::nr,np,ibase,ir,nbt,inn,i,j,k
   real(kr)::ein,rein,xl,yl,xh,yh,dx,x,y,xr,s,xa,xb,xc

   !--initialize
   ein=2*tm
   rein=1/ein
   g=0
   h=0
   s=0
   nr=nint(a(5))
   np=nint(a(6))
   ibase=6+2*nr
   ir=1
   nbt=nint(a(7))
   inn=nint(a(8))
   xh=a(ibase+1)
   yh=a(ibase+2)

   !--accumulate contributions to integrals
   do i=2,np
      xl=xh
      xh=a(ibase+2*i-1)
      yl=yh
      yh=a(ibase+2*i)
      if (i.gt.nbt) then
         ir=ir+1
         nbt=nint(a(6+2*ir-1))
         inn=nint(a(6+2*ir))
      endif
      if (xl.ne.xh) then
         ! the interval is divided at the photon energy whose recoil
         ! energy is the displacement threshold, where the damage
         ! function has a step (no rule converges across it)
         ! (DLA, IAEA, 18 Dec 2026)
         xb=sqrt(break*ein)
         do k=1,2
            xa=xl
            xc=xh
            if (xb.gt.xl.and.xb.lt.xh) then
               if (k.eq.1) xc=xb
               if (k.eq.2) xa=xb
            else if (k.eq.2) then
               exit
            endif
            dx=xc-xa
            do j=1,ng8
               x=xa+(1+g8x(j))*dx/2
               call terp1(xl,yl,xh,yh,x,y,inn)
               xr=x*x*rein
               g=g+g8w(j)*xr*dx*y
               h=h+g8w(j)*df(xr,z,awr+1,z,awr)*dx*y
               s=s+g8w(j)*dx*y
            enddo
         enddo
      endif
   enddo
   g=g/s
   h=h/s
   return
   end subroutine tabsqr

   subroutine disgam(e,egam,edam,z,awr)
   !-------------------------------------------------------------------
   ! Compute recoil and damage energy of discrete capture photons.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::e,egam,edam,z,awr
   ! internals
   real(kr),parameter::zero=0

   if (e.eq.zero) then
      return
   else
      egam=e*e*rtm/2
      edam=df(egam,z,awr+1,z,awr)
   endif
   return
   end subroutine disgam

   subroutine kcons2(c)
   !-------------------------------------------------------------------
   ! kkerma=2: kermas of one energy positive and consistent
   ! (DLA, IAEA, 14 Oct 2026).
   ! c(i), i=2..npk: energy-balance kermas of mtp(i); c(npk+i-1) and
   ! c(npk+npk-1+i-1): lower and upper kinematic limits.
   ! Partial kermas in the consistency set (disjoint, mt 302-441):
   ! all except the sums 303, 327, 401, the levels 351-391 when 304 is
   ! requested and the fission chances 319-321, 338 when 318 is.
   ! The lower limit of fission is y*EFR (nheat).  With m the lower
   ! limits,
   !   p    = max(balance, m)            for each partial of the set
   !   rmin = m301 - sum(m)               lower limit of the reactions
   !                                      not requested (>=0)
   !   mt301 = max(balance, m301, sum(m))
   ! and if sum(p) + rmin > mt301 (partials of a too large energy
   ! balance, e.g. photons given only in mt3 or the total below its
   ! limit) the excesses p-m are reduced by the same factor:
   !   p = m + lam*(p-m),  lam = (mt301-rmin-sum(m))/sum(p-m)
   ! so that all the kermas are >= their lower limits and
   ! mt301 - sum of the partials >= rmin >= 0 (lam=0: all at the lower
   ! limit, as kkerma=1 at the upper one).  Where the balance is good
   ! (lam=1, mt301 = balance) nothing is changed except the individual
   ! floors.  Partials outside the set: individual floor only.
   ! Deficits below tolk*mt301 (rounding of the 7-digit values, e.g.
   ! mt301 dominated by fission) are ignored.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::c(*)
   ! internals
   integer::i,i301,inc(50)
   real(kr)::b301,m301,sp,sm,rmin,t,av,ex,lam,cm
   real(kr),parameter::zero=0
   real(kr),parameter::tolk=1.e-6_kr

   i301=0
   do i=2,npk
      if (mtp(i).eq.301) i301=i
   enddo
   ! inc: -1 not changed, 0 individual floor, 1 consistency set
   ! (kset, shared with the kkerma=1 floor; DLA, IAEA, 20 Oct 2026)
   call kset(inc)
   sp=0
   sm=0
   do i=2,npk
      cm=c(npk+i-1)
      if (inc(i).eq.0) then
         c(i)=max(c(i),cm)
      else if (inc(i).eq.1) then
         c(i)=max(c(i),cm)
         sp=sp+c(i)
         sm=sm+cm
      endif
   enddo
   if (i301.eq.0) return
   b301=c(i301)
   m301=c(npk+i301-1)
   rmin=max(m301-sm,zero)
   t=max(b301,sm+rmin)
   av=max(t-rmin-sm,zero)
   ex=sp-sm
   lam=1
   if (ex-av.gt.tolk*t) lam=av/ex
   c(i301)=t
   if (lam.lt.1) then
      do i=2,npk
         if (inc(i).eq.1) then
            cm=c(npk+i-1)
            c(i)=cm+lam*(c(i)-cm)
         endif
      enddo
   endif
   return
   end subroutine kcons2

   subroutine kcons3(c,inpk)
   !-------------------------------------------------------------------
   ! kkerma=3: kkerma=2 (kcons2) and mt301 not above the kinematic
   ! upper limit of the groups of reactions (DLA, IAEA, 2 Nov 2026;
   ! groups without photon data also capped, 4 Nov 2026).
   ! Groups (accumulated by nheat and gheat after the kinematic limits,
   ! ngk words): 1 inelastic (mt4, 51-91), 2 capture (mt102), 3 (n,xn)
   ! (mt16, 17, 37, 152, 153, 875-891), 4 nonelastic.  For each group
   ! g = 1-3 at every energy, with or without photon data:
   !    ex(g) = max(0, balance(g) - max(upper(g), lower(g)))
   ! the energy of the balance above the kinematic upper limit (photon
   ! energy missing in the evaluation, which kkerma=2 deposits
   ! locally: an error of the evaluation, which must appear as missing
   ! photons, not as neutron heating).  The upper limit includes the
   ! known internal conversion (mf12 lo=2 lg=2 gp<1).  When photons are
   ! given in mt3 (lumped) they cannot be attributed to a group: the
   ! nonelastic group is used instead, if the reactions with charged
   ! particles are less than 30 % of the nonelastic cross section
   ! (their upper limit is the balance).  Fission, reactions with
   ! charged particles, mt5 and elastic are not capped.
   !    mt301 = max(mt301 - sum ex, lower limit of mt301)
   !    mt303 = max(mt303 - sum ex, its lower limit) if requested
   ! requested partials of a capped group (304, 351-391, 402, 316,
   ! 317, 337; all of them when the nonelastic group is capped) not
   ! above their own upper limit.  mt443, mt444 and the
   ! other partials are not changed.
   !-------------------------------------------------------------------
   ! externals
   real(kr)::c(*)
   integer::inpk
   ! internals
   integer::i,i301,g,kgb,mp,ig,npkt,inc(50)
   real(kr)::ex(4),ext,rch,c301o,sp,sm,rmin
   real(kr),parameter::zero=0
   real(kr),parameter::tolk=1.e-6_kr
   real(kr),parameter::rchmax=0.3e0_kr

   i301=0
   do i=2,npk
      if (mtp(i).eq.301) i301=i
   enddo
   if (i301.eq.0) return
   kgb=3*npk-2
   npkt=npk-1
   ex=0
   ! groups 1-3 capped at every energy, with or without photon data:
   ! photons missing in the evaluation are an error of the evaluation,
   ! their energy is not deposited locally (it appears as missing
   ! photons, not as neutron heating) (DLA, IAEA, 4 Nov 2026); the
   ! photons lumped in mt3: nonelastic group, as before
   if (lgph(4)) then
      rch=0
      if (c(kgb+14).gt.zero) rch=c(kgb+13)/c(kgb+14)
      if (rch.lt.rchmax.and.c(kgb+18).gt.zero)&
        ex(4)=max(zero,c(kgb+10)-max(c(kgb+12),c(kgb+11)))
      ! Many charged-particle reactions (rch >= rchmax): the group is
      ! capped as well below the lowest threshold of the reactions
      ! that emit a particle after a neutron ((n,2n), (n,n'x); enx3
      ! from gheat): every level that can be excited there is bound
      ! and can only emit photons, so the recoil is a true upper
      ! limit of inelastic scattering, with or without mt3 photons at
      ! that energy; the upper limit of the charged-particle reactions
      ! is their balance, so the cap takes only the energy that the
      ! photons of the file do not cover.  FENDL-3.2d N-14: no photon
      ! of the first level between 2.4795 MeV and the start of mf13
      ! mt3 at 2.6581 MeV, and photons on a 1 MeV grid across the
      ! structure of mt4 at 5.6-6.2 MeV: mt301 up to 22.6 % above
      ! mt443.  Above enx3 (8.09 MeV there) levels may decay by
      ! particles: not capped, as before.  (DLA, IAEA, 25 Dec 2026)
      if (rch.ge.rchmax.and.enx3.gt.zero.and.c(1).lt.enx3)&
        ex(4)=max(zero,c(kgb+10)-max(c(kgb+12),c(kgb+11)))
   else
      do g=1,3
         ex(g)=max(zero,c(kgb+3*g-2)-max(c(kgb+3*g),c(kgb+3*g-1)))
      enddo
   endif
   ext=sum(ex)
   if (ext.le.tolk*abs(c(i301))) then
      if (mtp(inpk).eq.301) call kdiag3(c,i301,ex)
      return
   endif
   c301o=c(i301)
   c(i301)=max(c(i301)-ext,c(i301+npkt))
   do i=2,npk
      mp=mtp(i)
      if (mp.eq.303) c(i)=max(c(i)-ext,c(i+npkt))
      ig=0
      if (mp.eq.304.or.(mp.ge.351.and.mp.le.391)) ig=1
      if (mp.eq.402) ig=2
      if (mp.eq.316.or.mp.eq.317.or.mp.eq.337) ig=3
      ! (photons in mt3: the partials of the groups 1-3 are capped
      ! where the nonelastic group is)
      if (ig.gt.0) then
         if (ex(ig).gt.zero.or.ex(4).gt.zero)&
           c(i)=min(c(i),max(c(i+2*npkt),c(i+npkt)))
      else if (ex(4).gt.zero.and.mp.ge.304.and.&
        .not.(mp.ge.318.and.mp.le.321).and.mp.ne.338.and.&
        .not.(mp.ge.442.and.mp.le.447)) then
         ! Photons lumped in mt3, nonelastic group capped: the other
         ! partials of nonelastic reactions as well (not fission).  A
         ! reaction to discrete levels with a charged particle has an
         ! exact kinematic limit; where the photons of the file do not
         ! cover the energy of its levels the partial stayed above
         ! it, and mt301, which is not below the sum of the partials
         ! requested (below), depended on the list: FENDL-3.2d N-14
         ! with 403-407 requested, +2.1 % at 5.75 MeV.  For a reaction
         ! without such a limit the upper limit is its balance before
         ! the photons: no change.  (DLA, IAEA, 25 Dec 2026)
         c(i)=min(c(i),max(c(i+2*npkt),c(i+npkt)))
      endif
   enddo
   ! mt301 not below the sum of the disjoint partials plus the lower
   ! limit of the reactions not requested (as kcons2): the cap of the
   ! group (group accumulators) and the caps of the partials (their own
   ! limits) can differ slightly (Hf-178 1e-3) (DLA, IAEA, 2 Nov 2026)
   call kset(inc)
   sp=0
   sm=0
   do i=2,npk
      if (inc(i).eq.1) then
         sp=sp+c(i)
         sm=sm+c(i+npkt)
      endif
   enddo
   rmin=max(c(i301+npkt)-sm,zero)
   if (c(i301).lt.sp+rmin) c(i301)=sp+rmin
   ! statistics, once (pass of mt301)
   if (mtp(inpk).eq.301) then
      do g=1,4
         if (ex(g).gt.tolk*abs(c301o)) ncap3(g)=ncap3(g)+1
      enddo
      call kdiag3(c,i301,ex)
      if (c301o.gt.zero) then
         if ((c301o-c(i301))/c301o.gt.rcap3) then
            rcap3=(c301o-c(i301))/c301o
            ecap3=c(1)
            dcap3=c301o-c(i301)
         endif
      endif
   endif
   return
   end subroutine kcons3

   subroutine kdiag3(c,i301,ex)
   !-------------------------------------------------------------------
   ! kkerma=3 diagnostic: trapezoidal integrals over the energy bands
   ! eb3 of the energy removed per group (ex), of the group balances,
   ! of mt301 (after the cap) and of mt443 (if requested); first
   ! temperature only (a lower energy starts the next one).
   ! Printed by hout; no kerma is changed (DLA, IAEA, 4 Nov 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::c(*),ex(4)
   integer::i301
   ! internals
   integer::g,ib,i,kgb,i443
   real(kr)::e,em,de,ba(4),hh(2)
   if (ist3.eq.2) return
   e=c(1)
   ! a lower energy starts the next temperature; equal energies
   ! (discontinuities) belong to this one (DLA, IAEA, 4 Nov 2026)
   if (ist3.eq.1.and.e.lt.ep3) then
      ist3=2
      return
   endif
   kgb=3*npk-2
   i443=0
   do i=2,npk
      if (mtp(i).eq.443) i443=i
   enddo
   do g=1,4
      ba(g)=c(kgb+3*g-2)
   enddo
   hh(1)=c(i301)
   hh(2)=0
   if (i443.gt.0) hh(2)=c(i443)
   if (ist3.eq.1) then
      em=(e+ep3)/2
      de=e-ep3
      ib=1
      do while (ib.lt.nbd3.and.em.ge.eb3(ib+1))
         ib=ib+1
      enddo
      do g=1,4
         cap3(g,ib)=cap3(g,ib)+de*(ex(g)+exp3(g))/2
         bal3(g,ib)=bal3(g,ib)+de*(ba(g)+bap3(g))/2
      enddo
      do i=1,2
         h3d(i,ib)=h3d(i,ib)+de*(hh(i)+hp3(i))/2
      enddo
   endif
   ist3=1
   ep3=e
   exp3=ex
   bap3=ba
   hp3=hh
   return
   end subroutine kdiag3

   integer function kgrp(mt)
   !-------------------------------------------------------------------
   ! kkerma=3 group of a reaction: 1 inelastic, 2 capture, 3 (n,xn),
   ! 0 other (DLA, IAEA, 2 Nov 2026)
   !-------------------------------------------------------------------
   integer::mt
   kgrp=0
   if (mt.eq.4.or.(mt.ge.51.and.mt.le.91)) kgrp=1
   if (mt.eq.102) kgrp=2
   if (mt.eq.16.or.mt.eq.17.or.mt.eq.37.or.mt.eq.152.or.mt.eq.153&
     .or.(mt.ge.875.and.mt.le.891)) kgrp=3
   return
   end function kgrp

   logical function lchrg(mt)
   !-------------------------------------------------------------------
   ! reaction with emitted charged particles (DLA, IAEA, 2 Nov 2026)
   !-------------------------------------------------------------------
   integer::mt
   integer::nn,nc,zc(3),ac(3)
   lchrg=.false.
   if (mt.ge.103.and.mt.le.117) lchrg=.true.
   if (mt.ge.600.and.mt.le.849) lchrg=.true.
   if (.not.lchrg) then
      call mulpart(mt,nn,nc,zc,ac)
      if (nc.gt.0) lchrg=.true.
   endif
   return
   end function lchrg

   logical function cpng(mt,izg,ng)
   !-------------------------------------------------------------------
   ! True when the reaction mt emits a light charged particle (p, d, t,
   ! he3, alpha) that is not among the products izg(1:ng) given in its
   ! File 6 section (DLA, IAEA, 24 Dec 2026)
   !-------------------------------------------------------------------
   integer::mt,ng
   integer::izg(*)
   integer::nn,nc,zc(3),ac(3),i,j,iz
   logical::found
   cpng=.false.
   nc=0
   zc=0
   ac=0
   if (mt.eq.103.or.(mt.ge.600.and.mt.le.649)) then
      nc=1
      zc(1)=1
      ac(1)=1
   else if (mt.eq.104.or.(mt.ge.650.and.mt.le.699)) then
      nc=1
      zc(1)=1
      ac(1)=2
   else if (mt.eq.105.or.(mt.ge.700.and.mt.le.749)) then
      nc=1
      zc(1)=1
      ac(1)=3
   else if (mt.eq.106.or.(mt.ge.750.and.mt.le.799)) then
      nc=1
      zc(1)=2
      ac(1)=3
   else if (mt.eq.107.or.(mt.ge.800.and.mt.le.849)) then
      nc=1
      zc(1)=2
      ac(1)=4
   else
      call mulpart(mt,nn,nc,zc,ac)
   endif
   do i=1,nc
      iz=1000*zc(i)+ac(i)
      found=.false.
      do j=1,ng
         if (izg(j).eq.iz) found=.true.
      enddo
      if (.not.found) cpng=.true.
   enddo
   return
   end function cpng

   subroutine kset(inc)
   !-------------------------------------------------------------------
   ! Partial kermas of the consistency set of kkerma=1 and 2
   ! (DLA, IAEA, 20 Oct 2026; moved here from kcons2, unchanged).
   ! inc(i), i=2..npk: -1 not a partial (mt301, mt442 and above),
   ! 0 partial outside the set (sums 303, 327, 401; levels 351-391
   ! when 304 is requested; fission chances 319-321, 338 when 318
   ! is requested), 1 disjoint partial of the set.
   !-------------------------------------------------------------------
   ! externals
   integer::inc(*)
   ! internals
   integer::i,mt
   logical::l304,l318

   l304=.false.
   l318=.false.
   do i=2,npk
      if (mtp(i).eq.304) l304=.true.
      if (mtp(i).eq.318) l318=.true.
   enddo
   do i=2,npk
      mt=mtp(i)
      inc(i)=-1
      if (mt.le.301.or.lspec(mt)) cycle
      if (((mt.ge.319.and.mt.le.321).or.mt.eq.338).and.l318) then
         inc(i)=0
      else if (mt.eq.303.or.mt.eq.327.or.mt.eq.401) then
         inc(i)=0
      else if (mt.ge.351.and.mt.le.391.and.l304) then
         inc(i)=0
      else
         inc(i)=1
      endif
   enddo
   return
   end subroutine kset

   subroutine hout(iold)
   !-------------------------------------------------------------------
   ! Write the output tape with corrected dictionary and
   ! desired MT-s added.
   !-------------------------------------------------------------------
   use util ! provides openz,repoz,closz,error,sigfig
   use mainio ! provides nsyso
   use endf ! provides endf routines and variables
   ! externals
   integer::iold
   ! internals
   integer::nscr,npkk,npkt,npkd,npktd,i,ilist,inpk,nb,nw
   integer::nxn,k,mfi,mti,mtn,ia,nn
   integer::idict,idict1,nx,inow,nwd,n,ilo,ihi,j,ibase
   integer::iowr,mfnin,mtnin,mfnscr,mtnscr,inow6
   real(kr)::x,y,xlast,ylo,yhi,thin,rat,elo,test,e
   real(kr)::c(ncrec)
   integer::ncds(50)
   integer::npw,mtw(50),ncw(50)
   integer::mt302,mt304,mt318,mt402,mtkk,nflr,nneg,iu
   integer::i444,inck(50),ik
   integer::ib3,g3
   real(kr)::fr3(4),rt3
   real(kr)::f443,fsum,fk,efl1,efl2
   real(kr)::r318,e318
   real(kr)::flr,dflr
   character(4)::klo(50),khi(50)
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:),allocatable::b
   real(kr),dimension(:),allocatable::buf
   character(60)::strng
   character(4)::iblank='    '
   character(4)::idown='low '
   character(4)::iup='high'
   character(1),parameter::qu=''''
   real(kr),parameter::small=1.e-10_kr
   real(kr),parameter::big=1.e10_kr
   real(kr),parameter::emax=20.e6_kr
   real(kr),parameter::ecut=.01e6_kr
   real(kr),parameter::zero=0
   real(kr),parameter::ten=10
   real(kr),parameter::tolk1=1.e-5_kr
   integer,parameter::nwscr=10000

   ! allocate scratch storage for endf records and buffer
   allocate(scr(nwscr))
   allocate(buf(nbuf))

   !--construct tab1 records for the kerma factors
   n=0
   nscr=15
   if (nout.lt.0) nscr=-nscr
   call openz(nscr,1)
   call repoz(nscr)
   if (iprint.eq.1) write(nsyso,&
     '(/'' final kerma factors''/14x,''e'',8(11x,i3))')&
     (mtp(i),i=2,npk)
   npkk=npk
   if (kchk.eq.1) npkk=3*npk-2+ngk
   ! weights for the mt3 photons (DLA, IAEA, 18 Dec 2026)
   kw9=npkk
   npkk=npkk+nk9
   ! fixed part of the weights (DLA, IAEA, 24 Dec 2026)
   ka9=npkk
   na9=0
   if (kchk.eq.1) na9=nk9
   npkk=npkk+na9
   ! prompt photons of fission (DLA, IAEA, 24 Dec 2026)
   kb9=npkk
   nb9=0
   if (kchk.eq.1.and.mt458.eq.1) nb9=nk9
   npkk=npkk+nb9
   if (mgam.gt.0) npkk=npkk+3
   if (mgam.eq.0.and.i6.gt.0) npkk=npkk+1
   npkt=npk-1
   npkd=npk
   npktd=npkt
   do i=2,npk
      if (lspec(mtp(i))) then
         npkd=npkd-1
         npktd=npktd-1
      endif
   enddo
   mtkk=0
   mt302=0
   mt304=0
   mt318=0
   mt402=0
   i444=0
   if (kkerma.eq.1) then
      do i=2,npk
         if (mtp(i).eq.443) mtkk=i
         if (mtp(i).eq.444) i444=i
         if (mtp(i).eq.302) mt302=(npk-1)*2+i
         if (mtp(i).eq.304) mt304=(npk-1)*2+i
         if (mtp(i).eq.318) mt318=(npk-1)*2+i
         if (mtp(i).eq.402) mt402=(npk-1)*2+i
      enddo
      ! partials of the consistency set for the mt301 floor
      call kset(inck)
   endif
   ilist=1
   nsc=0
   math=matd
   mfh=3
   inpk=1
   r318=0
   e318=0
  105 continue
   inpk=inpk+1
   ! internal partial: nothing written (DLA, IAEA, 25 Dec 2026)
   if (lhidp(mtp(inpk))) then
      ncds(inpk)=0
      if (inpk.lt.npk) go to 105
      go to 107
   endif
   mth=mtp(inpk)
   nflr=0
   nneg=0
   dflr=0
   efl1=0
   efl2=0
   scr(1)=za
   scr(2)=awr
   scr(3)=0
   scr(4)=0
   scr(5)=0
   scr(6)=0
   call contio(0,0,nscr,scr,nb,nw)
   nn=0
   scr(1)=0
   scr(2)=0
   scr(5)=1
   scr(6)=0
   scr(7)=0
   scr(8)=2
   ibase=8
   i=0
   nw=0
  110 continue
   nn=nn+1
   if (nn.gt.ne) go to 125
   call finda(nn,c,npkk,iold,buf,nbuf)
   ! the values are rounded to 7 digits; the energy keeps the 9 digits
   ! of the grid of the pendf tape (the whole row was rounded to 7:
   ! repeated energies with different values in the heatr sections,
   ! shifted against the cross sections of the same tape)
   ! (DLA, IAEA, 21 Dec 2026)
   ! kkerma=2, 3: the record is rounded after the rules (below).  It
   ! was rounded before them, and where a rule removes nearly all of
   ! the energy balance (kkerma=3 with a capture without photon data:
   ! (e+q) sigma of 1e8 ev-b against a recoil of 5e3) mt301 was the
   ! difference of two numbers rounded to 7 digits: Cd-110 42 % of the
   ! nodes below the inelastic threshold off the sum of its partials,
   ! up to +12.5 % (DLA, IAEA, 24 Dec 2026)
   if (kkerma.lt.2) then
      do j=2,npkk
         if (c(j).gt.big) then
            c(j)=sigfig(c(j),6,0)
         else
            c(j)=sigfig(c(j),7,0)
         endif
      enddo
   endif
   c(1)=sigfig(c(1),9,0)
   e=c(1)
   ! kkerma=0, warning where the energy-balance kerma is
   ! below the lower kinematic limit c(npk+inpk-1) (values unchanged)
   ! (DLA, IAEA, Oct 2026)
   if (kkerma.eq.0.and.kchk.eq.1.and.mth.ge.301.and..not.lspec(mth)) then
      flr=c(npk+inpk-1)
      if (c(inpk).lt.flr-abs(flr)*1.e-5_kr) then
         nflr=nflr+1
         dflr=max(dflr,flr-c(inpk))
         if (c(inpk).lt.zero) nneg=nneg+1
      endif
   endif
   ! kkerma=2, energy balance made positive and
   ! consistent at each energy (kcons2): all the kermas of this energy
   ! are set together, as kkerma=1 does with the kinematic values
   ! (DLA, IAEA, 14 Oct 2026)
   if (kkerma.ge.2) then
      flr=c(inpk)
      if (flr.gt.big) then
         flr=sigfig(flr,6,0)
      else
         flr=sigfig(flr,7,0)
      endif
      call kcons2(c)
      if (kkerma.eq.3) call kcons3(c,inpk)
      ! the record is rounded here, after the rules (DLA, IAEA,
      ! 24 Dec 2026)
      do j=2,npkk
         if (c(j).gt.big) then
            c(j)=sigfig(c(j),6,0)
         else
            c(j)=sigfig(c(j),7,0)
         endif
      enddo
      ! counted if above the rounding of the 7-digit values
      if (mth.ge.301.and..not.lspec(mth).and.abs(c(inpk)-flr).gt.&
        1.e-6_kr*max(abs(c(inpk)),abs(flr))) then
         nflr=nflr+1
         if (c(inpk).lt.flr) nneg=nneg+1
         dflr=max(dflr,abs(c(inpk)-flr))
      endif
   endif
   ! kkerma=1, largest excess of the kinematic mt318 over
   ! the energy balance (prompt fission photons in the limit h0)
   ! (DLA, IAEA, 18 Oct 2026)
   if (kkerma.eq.1.and.mth.eq.318.and.mt318.ne.0) then
      if (c(inpk).gt.zero.and.c(mt318).gt.c(inpk)) then
         if (c(mt318)/c(inpk)-1.gt.r318) then
            r318=c(mt318)/c(inpk)-1
            e318=e
         endif
      endif
   endif
   if (iprint.eq.1.and.abs(e-elist(ilist)).le.small*e) then
      ihi=0
      ilo=0
      if (lprk.eq.1) then
         ihi=0
         ilo=0
         do j=2,npkd
            read(iblank,'(a4)') klo(j)
            test=c(j+npkt)-c(j+npkt)/10
            if (c(j).lt.test) then
               read(idown,'(a4)') klo(j)
               ilo=1
            endif
            read(iblank,'(a4)') khi(j)
            test=c(j+2*npkt)+c(j+2*npkt)/10
            if (c(j).gt.test) then
               read(iup,'(a4)') khi(j)
               ihi=1
            endif
         enddo
      endif
      if (ilo.eq.1) write(nsyso,'('' '')')
      if (lprk.eq.1) write(nsyso,'(15x,8(6x,a4,4x))')&
        (klo(j),j=2,npkd)
      if (lprk.eq.1) write(nsyso,'(12x,''min'',1p,8e14.4)')&
        (c(npk+j),j=1,npktd)
      write(nsyso,'(1x,1p,9e14.4)') (c(j),j=1,npk)
      if (lprk.eq.1) write(nsyso,'(12x,''max'',1p,8e14.4)')&
        (c(npk+npkt+j),j=1,npktd)
      if (ihi.eq.1) write(nsyso,'(15x,8(6x,a4,4x))')&
        (khi(j),j=2,npkd)
   endif
   if (e.ge.elist(ilist)) ilist=ilist+1
   if (i.gt.0) go to 118
   if (c(inpk).eq.zero.and.i.eq.0.and.ibase.eq.8) go to 110
   if (nw.gt.0) go to 118
   n=ne-nn+1
   scr(6)=n
   scr(7)=n
  118 continue
   i=i+2
   scr(ibase+i-1)=c(1)
   scr(ibase+i)=c(inpk)
   if (kkerma.eq.1) then
     if (mth.eq.301) scr(ibase+i)=c(mtkk)
     ! kkerma=1 floor of mt301 (DLA, IAEA, 20 Oct 2026).
     ! mt301 = max(mt443, mt444, sum of the partials written) at each
     ! energy, i.e. the largest of the kinematic upper limit, the
     ! damage energy (a lower bound of the recoil energy, part of
     ! mt301) and the sum of the disjoint partial kermas of the set
     ! (kset; the values written on the tape: kinematic limits of
     ! 302, 304, 318, 402, the other partials as computed, negative
     ! ones counted as 0).  mt443 is the sum of the reaction limits
     ! and is below them only when a reaction of the evaluation gives
     ! more energy to neutrons and photons than e+q (e.g. ENDF/B-VIII.1
     ! Cd-114/116, Lu-175/176 mt17 at 15-20 MeV).  The floor keeps
     ! mt301 >= mt444 (ace heating and damage) and
     ! mt301 - mt302 - mt318 - mt402 >= 0 (purr heating tables) in
     ! the whole energy range; mt443 and the partials are written
     ! unchanged (diagnostics).  Differences below tolk1*mt443 are
     ! ignored: tolk1=1e-5, because the sum of several 7-digit
     ! partials can exceed mt301 by 1-2e-6 in the resolved
     ! resonances (U-235 at 11.6 eV) without any inconsistency;
     ! the smallest real case found is 1.5e-3 (20 Oct 2026).
     ! kkerma=2 (kcons2) starts from the energy balance instead:
     ! mt301 = max(balance, lower limit, sum of the partial limits),
     ! the lower limits including the damage energy.
     if (mth.eq.301) then
        f443=c(mtkk)
        fsum=0
        do ik=2,npk
           if (inck(ik).ne.1) cycle
           fk=c(ik)
           if (ik.eq.mt302-2*(npk-1)) fk=c(mt302)
           if (ik.eq.mt304-2*(npk-1)) fk=c(mt304)
           if (ik.eq.mt318-2*(npk-1)) fk=c(mt318)
           if (ik.eq.mt402-2*(npk-1)) fk=c(mt402)
           fsum=fsum+max(fk,zero)
        enddo
        fk=fsum
        if (i444.gt.0) fk=max(fk,c(i444))
        if (fk.gt.f443+tolk1*abs(f443)) then
           scr(ibase+i)=fk
           nflr=nflr+1
           if (f443.lt.zero) nneg=nneg+1
           dflr=max(dflr,fk-f443)
           if (efl1.eq.zero) efl1=c(1)
           efl2=c(1)
        endif
     endif
     if (mth.eq.302) scr(ibase+i)=c(mt302)
     if (mth.eq.304) scr(ibase+i)=c(mt304)
     if (mth.eq.318) scr(ibase+i)=c(mt318)
     if (mth.eq.402) scr(ibase+i)=c(mt402)
   endif
   if (i.lt.npage.and.nn.ne.ne) go to 110
   if (ibase.eq.0) go to 120
   call tab1io(0,0,nscr,scr,nb,nw)
   if (nn.eq.ne) go to 130
   ibase=0
   i=0
   go to 110
  120 continue
   call moreio(0,0,nscr,scr,nb,nw)
   if (nn.eq.ne) go to 130
   i=0
   go to 110
   ! all zeroes for this mt
  125 continue
   scr(6)=2
   scr(7)=2
   scr(9)=efirst
   scr(10)=0
   scr(11)=elast
   scr(12)=0
   nw=12
   call tab1io(0,0,nscr,scr,nb,nw)
   n=2
  130 continue
   call asend(0,nscr)
   ncds(inpk)=3+(n+2)/3
   ! messages of at most 72 characters per line
   ! (DLA, IAEA, Oct 2026)
   do k=1,2
      iu=nsyso
      if (k.eq.2) iu=nsyse
      if (kkerma.eq.0.and.nflr.gt.0) then
         write(iu,'(/'' ---warning: mt'',i3,&
           &'' (energy balance) below the lower kinematic limit''/&
           &''   at'',i7,'' energies, negative at'',i7,&
           &'', max. deficit'',1p,e10.3,'' ev-b''/&
           &''   inconsistent photon/neutron data of the evaluation''/&
           &''   (values not changed; kkerma=2 sets them to the limit)'')')&
           mtp(inpk),nflr,nneg,dflr
      endif
      if (kkerma.ge.2.and.nflr.gt.0) then
         write(iu,'(/'' kkerma='',i1,'': mt'',i3,'' changed at'',i7,&
           &'' energies ('',i7,'' lowered)''/&
           &''   max. change'',1p,e10.3,'' ev-b'')')&
           kkerma,mtp(inpk),nflr,nneg,dflr
      endif
      ! kkerma=3: energy removed above the kinematic upper limit of
      ! the groups (DLA, IAEA, 2 Nov 2026; all groups 4 Nov 2026)
      if (kkerma.eq.3.and.mtp(inpk).eq.301) then
         if (sum(ncap3).gt.0) then
            write(iu,'(/'' kkerma=3: mt301 lowered to the kinematic'',&
              &'' upper limit of the groups''/&
              &''   energies capped: inelastic'',i7,'', capture'',i7,&
              &'', (n,xn)'',i7,'', nonelastic (mt3 photons)'',i7/&
              &''   max. reduction'',1p,e10.3,'' (fraction of mt301)'',&
              &'' at'',e10.3,'' ev ('',e10.3,'' ev-b)'')')&
              ncap3,rcap3,ecap3,dcap3
         else
            write(iu,'(/'' kkerma=3: mt301 not above the kinematic'',&
              &'' upper limit of the groups'')')
         endif
         write(iu,'(''   groups with photon data: inelastic '',l1,&
           &'', capture '',l1,'', (n,xn) '',l1,'', mt3 (lumped) '',l1)')&
           lgph
         ! diagnostic by energy band (DLA, IAEA, 4 Nov 2026)
         write(iu,'(/'' kkerma=3 diagnostic (first temperature): '',&
           &''energy removed above the kinematic upper limit''/&
           &''   (integral over the band, ev-b-ev) and fraction of '',&
           &''the group energy balance;''/&
           &''   mt301/mt443 = ratio of the band integrals''/&
           &''   band (ev)          inelastic        capture   '',&
           &''      (n,xn)       nonel(mt3)     mt301/mt443'')')
         do ib3=1,nbd3
            do g3=1,4
               fr3(g3)=0
               if (bal3(g3,ib3).gt.0) fr3(g3)=cap3(g3,ib3)/bal3(g3,ib3)
            enddo
            rt3=0
            if (h3d(2,ib3).gt.0) rt3=h3d(1,ib3)/h3d(2,ib3)
            write(iu,'(1x,1p,e8.1,''-'',e8.1,4(e10.3,0p,f6.3,1p),&
              &0p,f10.4)') eb3(ib3),min(eb3(ib3+1),9.99e9_kr),&
              (cap3(g3,ib3),fr3(g3),g3=1,4),rt3
         enddo
         write(iu,'(''   removed energy = photon energy missing in '',&
           &''the evaluation (not deposited locally);''/&
           &''   it appears as missing photons in a coupled '',&
           &''n-gamma transport'')')
      endif
      ! kkerma=1 floor of mt301 (DLA, IAEA, 20 Oct 2026)
      if (kkerma.eq.1.and.mtp(inpk).eq.301.and.nflr.gt.0) then
         write(iu,'(/'' kkerma=1: mt301 raised to max(mt443, mt444,'',&
           &'' sum of partials)''/''   at'',i7,'' energies ('',i7,&
           &'' with mt443<0), '',1p,e10.3,'' to'',e10.3,'' ev''/&
           &''   max. raise'',e10.3,'' ev-b; mt443 not changed''/&
           &''   (reactions with more energy in neutrons and''/&
           &''   photons than e+q in the evaluation)'')')&
           nflr,nneg,efl1,efl2,dflr
      endif
   enddo
   if (inpk.lt.npk) go to 105
  107 continue
   if (kkerma.eq.1) then
     write(nsyso,'(/'' total kerma (mt=301) '',&
       &''replaced by the kinematic kerma (mt=443).'')')
     write(nsyse,'(/'' total kerma (mt=301) '',&
       &''replaced by the kinematic kerma (mt=443).'')')
     ! floor (DLA, IAEA, 20 Oct 2026)
     do k=1,2
        iu=nsyso
        if (k.eq.2) iu=nsyse
        write(iu,'(''   (not below mt444 and the sum of the partials;'',&
          &'' see above)'')')
     enddo
     if (mt302.ne.0) then
       write(nsyso,'(/'' partial kerma mt=302 '',&
         &''replaced by the kinematic limit.'')')
       write(nsyse,'(/'' partial kerma mt=302 '',&
         &''replaced by the kinematic limit.'')')
     endif
     if (mt318.ne.0) then
       write(nsyso,'(/'' partial kerma mt=318 '',&
         &''replaced by the kinematic limit.'')')
       write(nsyse,'(/'' partial kerma mt=318 '',&
         &''replaced by the kinematic limit.'')')
       ! excess over the balance (DLA, IAEA, 18 Oct 2026)
       if (r318.gt.1.e-4_kr) then
          do k=1,2
             iu=nsyso
             if (k.eq.2) iu=nsyse
             write(iu,'(''   mt318 up to'',f6.2,'' % above the '',&
               &''energy balance (at'',1p,e10.3,'' ev):''/&
               &''   the limit includes the prompt fission photons'')')&
               100*r318,e318
          enddo
       endif
     endif
     if (mt402.ne.0) then
       write(nsyso,'(/'' partial kerma mt=402 '',&
         &''replaced by the kinematic limit.'')')
       write(nsyse,'(/'' partial kerma mt=402 '',&
         &''replaced by the kinematic limit.'')')
     endif
   endif
   call afend(0,nscr)
   call repoz(nscr)

   !--update dictionary in file 1
   call findf(matd,1,451,nin)
   call contio(nin,0,0,scr,nb,nw)
   nx=n2h
   inow=7
   if (iverf.ge.5) then
      call contio(nin,0,0,scr(inow),nb,nw)
      inow=inow+6
      if (iverf.eq.6) then
         call contio(nin,0,0,scr(inow),nb,nw)
         inow=inow+6
      endif
   endif
   call hdatio(nin,0,0,scr(inow),nb,nw)
   nwd=nint(scr(inow+4))
   if (iverf.ge.5) nx=nint(scr(inow+5))
   inow=inow+nw
   do while (nb.ne.0)
      call moreio(nin,0,0,scr(inow),nb,nw)
      inow=inow+nw
   enddo
   nw=nx
   idict=inow
   idict1=idict-1
   call dictio(nin,0,0,scr(idict),nb,nw)
   nw=inow+nw
   nw=6*(nx+20)
   if (nw.lt.npage+50) nw=npage+50
   allocate(b(nw))
   ! partials written to the tape: the internal ones are left out
   ! (DLA, IAEA, 25 Dec 2026)
   npw=1
   mtw(1)=0
   ncw(1)=0
   do i=2,npk
      if (.not.lhidp(mtp(i))) then
         npw=npw+1
         mtw(npw)=mtp(i)
         ncw(npw)=ncds(i)
      endif
   enddo
   inpk=2
   mtn=mtw(inpk)
   j=0

   !--loop over existing dictionary records
   do i=1,nx
      iowr=0
      ia=6*(i-1)
      mfi=nint(scr(idict1+ia+3))
      mti=nint(scr(idict1+ia+4))
      !--insert heating mt dictionary data (or overwrite
      !  original dictionary data with revised data).
      do while ((mfi.eq.3 .and. mtn.le.mti) .or.&
                (mfi.gt.3 .and. inpk.le.npw))
         if (mfi.eq.3 .and. mtn.eq.mti) iowr=1
         b(j+1)=0
         b(j+2)=0
         b(j+3)=3
         b(j+4)=mtw(inpk)
         b(j+5)=ncw(inpk)
         b(j+6)=0
         j=j+6
         inpk=inpk+1
         if (inpk.le.npw) then
            mtn=mtw(inpk)
         else
            mtn=10000
         endif
      enddo
      !--insert original dictionary data (unless the heating
      !  mt entry above was an overwrite of existing data).
      if (mfi.ne.3 .or. (mfi.eq.3 .and. iowr.eq.0)) then
         b(j+1)=0
         b(j+2)=0
         b(j+3)=mfi
         b(j+4)=mti
         b(j+5)=scr(idict1+ia+5)
         b(j+6)=scr(idict1+ia+6)
         j=j+6
      endif
   enddo
   !--insert rest of heating mt dictionary data, if any.
   do i=inpk,npw
      b(j+1)=0
      b(j+2)=0
      b(j+3)=3
      b(j+4)=mtw(i)
      b(j+5)=ncw(i)
      b(j+6)=0
      j=j+6
   enddo
   mth=451
   nxn=j/6
   inow=1
   if (iverf.le.4) scr(inow+5)=nxn
   call contio(0,nout,0,scr(inow),nb,nw)
   inow=inow+6
   if (iverf.eq.6) call contio(0,nout,0,scr(inow),nb,nw)
   if (iverf.eq.6) inow=inow+6
   if (iverf.gt.4) then
      call contio(0,nout,0,scr(inow),nb,nw)
      inow=inow+6
      scr(inow+5)=nxn
   endif
   nw=6+nwd
   call hdatio(0,nout,0,scr(inow),nb,nw)
   inow=inow+nw
   do while (nb.ne.0)
      call moreio(0,nout,0,scr(inow),nb,nw)
      inow=inow+nw
   enddo
   nw=nxn
   call dictio(0,nout,0,b,nb,nw)
   call tofend(nin,nout,0,scr)
   call tofend(nin,nout,0,scr)

   !--add new reactions to file 3.
   call contio(nin,0,0,scr,nb,nw)
   if (mfh.ne.3 .or. mth.eq.0) then
      write(strng,'("nin out of order.  read mfh,mth = ",2i5)')mfh,mth
      call error('hout',strng,' ')
   endif
   mfnin=mfh
   mtnin=mth
   inow=7
   call contio(nscr,0,0,scr(inow),nb,nw)
   if (mfh.ne.3 .or. mth.eq.0) then
      write(strng,'("nscr out of order.  read mfh,mth = ",2i5)')mfh,mth
      call error('hout',strng,' ')
   endif
   mfnscr=mfh
   mtnscr=mth
   inow6=inow+6
   do while (mfnin.eq.3 .and. mfnscr.eq.3)
      if (mtnin.lt.mtnscr) then
         mfh=mfnin
         mth=mtnin
         call contio(0,nout,0,scr,nb,nw)
         call tosend(nin,nout,0,scr(inow6))
         call contio(nin,0,0,scr,nb,nw)
         mfnin=mfh
         mtnin=mth
      elseif (mtnin.eq.mtnscr) then
         mfh=mfnscr
         mth=mtnscr
         call contio(0,nout,0,scr(inow),nb,nw)
         call tosend(nscr,nout,0,scr(inow6))
         call tosend(nin,0,0,scr(inow6))
         call contio(nin,0,0,scr,nb,nw)
         mfnin=mfh
         mtnin=mth
         call contio(nscr,0,0,scr(inow),nb,nw)
         mfnscr=mfh
         mtnscr=mth
      else
         do while (mtnin.ge.mtnscr .and. mfnscr.eq.3)
            mfh=mfnscr
            mth=mtnscr
            call contio(0,nout,0,scr(inow),nb,nw)
            call tosend(nscr,nout,0,scr(inow6))
            call contio(nscr,0,0,scr(inow),nb,nw)
            mfnscr=mfh
            mtnscr=mth
         enddo
      endif
   enddo
   if (mfnin.eq.3 .and. mfnscr.eq.0) then
      mfh=mfnin
      mth=mtnin
      call contio(0,nout,0,scr,nb,nw)
   elseif (mfnin.eq.0 .and. mfnscr.eq.3) then
      mfh=mfnscr
      mth=mtnscr
      call contio(0,nout,0,scr(inow),nb,nw)
      call tofend(nscr,nout,0,scr(inow6))
   elseif (mfnin.eq.0 .and. mfnscr.eq.0) then
      mfh=mfnin
      mth=mtnin
      call contio(0,nout,0,scr,nb,nw)
   endif
   call tomend(nin,nout,0,scr)
   deallocate(b)
   deallocate(scr)
   call closz(nscr)

   !--plot heating, photon energy production, and kinematic limits
   if (nplot.eq.0) go to 500
   write(nplot,'(''/'')')

   !--total heating
   !--log-log
   elo=1
   elo=elo/1000
   rat=emax/elo
   thin=ten**(log10(rat)/2500)
   ylo=big
   yhi=-big
   xlast=elo
   do i=1,ne
      call finda(i,c,npkk,iold,buf,nbuf)
      x=c(1)
      if (x.ge.thin*xlast) then
         if (c(2).gt.yhi) yhi=c(2)
         if (c(2).lt.ylo) ylo=c(2)
         if (c(2+npkt).gt.yhi) yhi=c(2+npkt)
         if (c(2+npkt).lt.ylo) ylo=c(2+npkt)
         if (c(2+2*npkt).gt.yhi) yhi=c(2+2*npkt)
         if (c(2+2*npkt).lt.ylo) ylo=c(2+2*npkt)
         xlast=x
      endif
   enddo
   if (ylo.le.zero) ylo=small
   if (yhi.le.zero) yhi=small
   do k=1,3
      if (k.eq.1) then
         write(nplot,'(''1/'')')
         write(nplot,'(a,''Energy-Balance Check'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''4 0 2 1/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy (e<v>)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(a,''<h>eating (e<v>-barns)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<u>pper limit'',a,''/'')') qu,qu
      else if (k.eq.2) then
         write(nplot,'(''2/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy-balance heating'',a,''/'')') qu,qu
      else
         write(nplot,'(''3/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<l>ower limit'',a,''/'')') qu,qu
      endif
      write(nplot,'(''0/'')')
      xlast=elo
      j=0
      do i=1,ne
         call finda(i,c,npkk,iold,buf,nbuf)
         x=c(1)
         if (k.eq.1) y=c(2+2*npkt)
         if (k.eq.2) y=c(2)
         if (k.eq.3) y=c(2+npkt)
         if (x.ge.thin*xlast.and.j.lt.2500) then
            j=j+1
            if (y.le.zero) y=small
            write(nplot,'(1p,2e14.6,''/'')') x,y
            xlast=x
         endif
      enddo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,ylo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,yhi
      write(nplot,'(''/ end'')')
   enddo

   !--total heating
   !--lin-lin
   thin=emax/2500
   ylo=big
   yhi=-big
   xlast=ecut
   do i=1,ne
      call finda(i,c,npkk,iold,buf,nbuf)
      x=c(1)
      if (x.ge.xlast+thin) then
         if (c(2).gt.yhi) yhi=c(2)
         if (c(2).lt.ylo) ylo=c(2)
         if (c(2+npkt).gt.yhi) yhi=c(2+npkt)
         if (c(2+npkt).lt.ylo) ylo=c(2+npkt)
         if (c(2+2*npkt).gt.yhi) yhi=c(2+2*npkt)
         if (c(2+2*npkt).lt.ylo) ylo=c(2+2*npkt)
         xlast=x
      endif
   enddo
   do k=1,3
      if (k.eq.1) then
         write(nplot,'(''1/'')')
         write(nplot,'(a,''Energy-Balance Check'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''1 0 2 1/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy (e<v>)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(a,''<h>eating (e<v>-barns)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<u>pper limit>'',a,''/'')') qu,qu
      else if (k.eq.2) then
         write(nplot,'(''2/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy-balance heating'',a,''/'')') qu,qu
      else
         write(nplot,'(''3/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<l>ower limit'',a,''/'')')qu,qu
      endif
      write(nplot,'(''0/'')')
      xlast=ecut
      j=0
      do i=1,ne
         call finda(i,c,npkk,iold,buf,nbuf)
         x=c(1)
         if (k.eq.1) y=c(2+2*npkt)
         if (k.eq.2) y=c(2)
         if (k.eq.3) y=c(2+npkt)
         if (x.ge.xlast+thin.and.j.lt.2500) then
            j=j+1
            write(nplot,'(1p,2e14.6,''/'')') x,y
            xlast=x
         endif
      enddo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,ylo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,yhi
      write(nplot,'(''/ end'')')
   enddo

   !--photon energy production
   !--log-log
   if (mt303.eq.0) go to 490
   elo=1
   elo=elo/1000
   rat=emax/elo
   thin=ten**(log10(rat)/2500)
   ylo=big
   yhi=-big
   xlast=elo
   do i=1,ne
      call finda(i,c,npkk,iold,buf,nbuf)
      x=c(1)
      if (x.ge.thin*xlast) then
         y=c(npkk-1)+c(mt303)-c(mt303+npkt)+c(npkk-2)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         y=c(npkk-1)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         y=c(npkk-1)+c(mt303)-c(mt303+2*npkt)+c(npkk-2)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         xlast=x
      endif
   enddo
   if (ylo.le.zero) ylo=small
   if (yhi.le.zero) yhi=small
   do k=1,3
      if (k.eq.1) then
         write(nplot,'(''1/'')')
         write(nplot,'(a,''Energy-Balance Check'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''4 0 2 1/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy (e<v>)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(a,''<p>hoton energy prod (e<v>-barns)'',&
           &a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<u>pper limit'',a,''/'')') qu,qu
      else if (k.eq.2) then
         write(nplot,'(''2/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<p>hoton energy production'',a,''/'')')&
           qu,qu
      else
         write(nplot,'(''3/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<l>ower limit'',a,''/'')') qu,qu
      endif
      write(nplot,'(''0/'')')
      xlast=elo
      j=0
      do i=1,ne
         call finda(i,c,npkk,iold,buf,nbuf)
         x=c(1)
         if (k.eq.1) y=c(npkk-1)+c(mt303)-c(mt303+npkt)+c(npkk-2)
         if (k.eq.2) y=c(npkk-1)
         if (k.eq.3) y=c(npkk-1)+c(mt303)-c(mt303+2*npkt)+c(npkk-2)
         if (x.ge.thin*xlast.and.j.lt.2500) then
            j=j+1
            if (y.le.zero) y=small
            write(nplot,'(1p,2e14.6,''/'')') x,y
            xlast=x
         endif
      enddo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,ylo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,yhi
      write(nplot,'(''/ end'')')
   enddo

   !--photon energy production
   !--lin-lin
   thin=emax/2500
   ylo=big
   yhi=-big
   xlast=ecut
   do i=1,ne
      call finda(i,c,npkk,iold,buf,nbuf)
      x=c(1)
      if (x.ge.xlast+thin) then
         y=c(npkk-1)+c(mt303)-c(mt303+npkt)+c(npkk-2)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         y=c(npkk-1)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         y=c(npkk-1)+c(mt303)-c(mt303+2*npkt)+c(npkk-2)
         if (y.gt.yhi) yhi=y
         if (y.lt.ylo) ylo=y
         xlast=x
      endif
   enddo
   do k=1,3
      if (k.eq.1) then
         write(nplot,'(''1/'')')
         write(nplot,'(a,''Energy-Balance Check'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''1 0 2 1/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<e>nergy (e<v>)'',a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(a,''<p>hoton energy prod (e<v>-barns)'',&
           &a,''/'')') qu,qu
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<u>pper limit'',a,''/'')') qu,qu
      else if (k.eq.2) then
         write(nplot,'(''2/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''/'')')
         write(nplot,'(a,''<p>hoton energy production'',a,''/'')')&
           qu,qu
      else
         write(nplot,'(''3/'')')
         write(nplot,'(''/'')')
         write(nplot,'(''0 0 4/'')')
         write(nplot,'(a,''<l>ower limit'',a,''/'')') qu,qu
      endif
      write(nplot,'(''0/'')')
      xlast=ecut
      j=0
      do i=1,ne
         call finda(i,c,npkk,iold,buf,nbuf)
         x=c(1)
         if (k.eq.1) y=c(npkk-1)+c(mt303)-c(mt303+npkt)+c(npkk-2)
         if (k.eq.2) y=c(npkk-1)
         if (k.eq.3) y=c(npkk-1)+c(mt303)-c(mt303+2*npkt)+c(npkk-2)
         if (x.ge.xlast+thin.and.j.lt.2500) then
            j=j+1
            write(nplot,'(1p,2e14.6,''/'')') x,y
            xlast=x
         endif
      enddo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,ylo
      if (k.eq.1) write(nplot,'(1p,2e14.6,''/'')') x,yhi
      write(nplot,'(''/ end'')')
   enddo

   !--plotting finished
  490 continue
   write(nplot,'(''99/'')')
   call closz(nplot)
  500 continue
   deallocate(buf)
   return
   end subroutine hout

end module heatm
