module unresm
   ! module to provide unresr for NJOY2016
   use locale
   use mathm, only: unfac
   ! (shared by reconr, unresr, purr and errorr) (DLA, IAEA, 31 Dec 2026)
   implicit none
   private
   public unresr

   !global variables for unresr
   integer::nendf,nin,nout,nscr
   ! threshold of the inelastic scattering, for the competitive widths
   ! (DLA, IAEA, 28 Dec 2026)
   real(kr)::ethinl
   ! mt1 of the evaluation and mt1 of the pendf tape at the energies of
   ! the unresolved table, and largest differences with the total of
   ! the reactions (DLA, IAEA, 28 Dec 2026)
   real(kr),dimension(:),allocatable::tevl,tpnd,eunb
   integer::nevt,npdt
   real(kr)::devt,eevt,dpdt,epdt
   real(kr),parameter::tolevt=1.e-3_kr
   integer::nunr,matd,nsigz
   integer::intunr,lssf,nro,naps
   integer::isot(20),modet(20),ibaset(20),nsect
   real(kr)::abnt(20),elt(20),eht(20)
   real(kr)::tr(62,62),ti(62,62)
   real(kr),dimension(:),allocatable::tempu
   ! validity checks of the etox method (DLA, IAEA, 9 Dec 2026):
   ! points (energy, sigma zero) with sigma zero plus the effective
   ! background <= 0 (nsgm), with 1-yj or 1-yk <= 0.001 (the isolated
   ! resonance sum exceeds the level spacing, nyjk) and with negative
   ! cross sections (nneg); first and last energy of each kind
   integer::nsgm,nyjk,nneg,nsgr
   real(kr)::esgm(2),eyjk(2),eneg(2)
   ! energies with no sigma0 of card 4 in [sigma_t,inf/50, 10
   ! sigma_t,inf] (DLA, IAEA, 14 Dec 2026)
   real(kr)::esgr(2)
   ! parameters required outside their tabulated energy grid (ngrd),
   ! first and last energy (DLA, IAEA, 10 Dec 2026)
   integer::ngrd
   real(kr)::egrd(2)
   ! energies where the overlap indicator (<Gamma>+Delta)/D of a
   ! sequence exceeds trov (nrov), first and last energy, largest
   ! value (rovg) (DLA, IAEA, 10 Dec 2026)
   integer::nrov
   real(kr)::erov(2),rovg
   real(kr),parameter::trov=0.3e0_kr
   ! size of the unresolved energy grid eunr (moved here from unresr
   ! for the check in ilist, DLA, IAEA, 10 Dec 2026)
   ! (150 before; largest need known 139, JEFF-4.0 Eu-152)
   ! (DLA, IAEA, 31 Dec 2026)
   integer,parameter::maxeunr=300
   ! scratch storage: a table of ne energies needs 12+6*ne words, not
   ! checked before (1000 words, 164 energies: the memory was
   ! overwritten, LANL too) (DLA, IAEA, 31 Dec 2026)
   integer,parameter::maxscr=5000
   ! method for the self-shielded cross sections (input iurm; DLA,
   ! IAEA, 10 Dec 2026): 0 etox (LANL), 1 Laplace (exponential
   ! moments with GOE level statistics, no ladder sampling)
   integer::iurm
   ! probability tables (DLA, IAEA, 14 Dec 2026): nbnd bands (0 none,
   ! 2-6, one more with a floor band), fitted at the sigma0 of card 4
   ! (itab=0) or at internal points relative to <sigt> (itab=1)
   integer::nbnd,itab
   logical::ltab
   integer,parameter::nzin=10
   real(kr)::zint(nzin)
   real(kr),dimension(:,:),allocatable::szi
   ! Laplace method: points (energy, sigma0) where the t integral was
   ! cut at the minimum of its integrand (single-level totals below
   ! zero), first and last energy
   integer::ncut
   real(kr)::ecut(2)
   ! Laplace method: energies where single-level totals below zero are
   ! present in the model (T(t) grows again at large t), first and
   ! last energy
   integer::nnsl
   real(kr)::ensl(2)
   ! Laplace method: floor of the total cross section (input smin, as
   ! purr; DLA, IAEA, 11 Dec 2026): 0 none, >0 fraction of
   ! min(sigma_t,inf, sigma_pot) (at most fmaxr), <0 |smin| barns
   ! (at most fmaxr*min(sigma_t,inf, sigma_pot)); energies where the
   ! floor acts (nflr) and where a barn value was reduced (nsmr), first
   ! and last energy
   real(kr)::smin
   real(kr),parameter::fmaxr=0.1e0_kr
   integer::nflr,nsmr,nflb
   real(kr)::eflr(2),esmr(2),eflb(2)
   ! probability tables of the Laplace method, nbnd=2-6 bands
   ! (DLA, IAEA, 12 Dec 2026): moments of each sigma0 and of the dilute
   ! limit sdil (umom), table of the current energy (utab: probability,
   ! total, elastic, fission, capture of each band), competition flags
   ! of mt153 (iinel, iabso, as purr) and counters of the messages
   ! (bands reduced, bands split to keep nbin, negative partials,
   ! bondarenko of the table off mt152 by more than tptab)
   integer,parameter::mxbnd=7
   real(kr),parameter::sdil=1.e10_kr
   real(kr),parameter::tptab=1.e-3_kr
   real(kr),dimension(:,:),allocatable::umom
   real(kr)::utab(5,mxbnd),ubmin
   ! floor band (DLA, IAEA, 13 Dec 2026): ufl = probability, total,
   ! elastic, fission, capture, other of the part below the floor
   logical::lufl
   real(kr)::ufl(6)
   ! moments, floor and floor band of each energy, stored for the
   ! tables built once all the energies are done (DLA, IAEA,
   ! 13 Dec 2026)
   integer::ieu
   real(kr),dimension(:,:,:),allocatable::smom
   real(kr),dimension(:,:),allocatable::sfl
   real(kr),dimension(:),allocatable::sbm
   logical,dimension(:),allocatable::slfl
   integer::nflz,nbfl
   real(kr)::eflz(2),ebfl(2)
   real(kr),parameter::elmin=1.e-6_kr
   ! probability of the floor above which the material has one band
   ! more (iurm+1) for it (DLA, IAEA, 13 Dec 2026)
   real(kr),parameter::fmore=1.e-2_kr
   integer::iinel,iabso
   real(kr)::ecomp
   integer::nbred,nbsp,nbneg,nbchk,nb2
   real(kr)::ebred(2),ebsp(2),ebneg(2),ebchk(2),dbchk,eb2(2)
   ! Laplace method, numerical parameters (convergence study of the
   ! prototype: factors within 0.2% of a tight reference where no cut
   ! is needed; Porter-Thomas nodes: averages within 0.03%):
   !   lnt   largest number of points of the t grid
   !   lnwn  Porter-Thomas nodes of the neutron width (Gauss-Legendre
   !         in ln x, two panels)
   !   lnwf  Porter-Thomas nodes of the fission width
   !   lnde  energies of the single-resonance profiles (sinh grid)
   !   lnfd  bins per level spacing of the GOE kernel
   !   wfd   half width of the GOE window (level spacings)
   !   rmxl  minimum half range of the profile grid (level spacings)
   integer,parameter::lnt=320
   ! lpo   points of the t grid per octave (geometric grid); ntl
   !       points used at this energy (at most lnt)
   integer,parameter::lpo=6
   integer::ntl
   integer,parameter::lnwn=24
   integer,parameter::lnwf=24
   ! lnw3  nodes of the fission and of the competitive width when both
   !       are present
   integer,parameter::lnw3=16
   integer,parameter::lnde=800
   integer,parameter::lnfd=10
   ! lfst  stride of the t points where the GOE determinant is computed
   !       (cubic in ln t in between, through the four nearest stride
   !       points)
   integer,parameter::lfst=8
   ! tfre  largest departure of that cubic from the straight line at
   !       mid interval (ln det or a Palm factor); beyond it the
   !       determinant is computed at every point of the interval:
   !       1e-2 for the bondarenko values (iurm=1), 1e-4 with the
   !       probability tables (nbnd>=2), whose moments need the
   !       transform consistent with its derivative (the tilted
   !       means) to ~1e-5 (with 1e-2, ~1e-3: spurious bands)
   !       (DLA, IAEA, 12 Dec 2026)
   real(kr)::tfre=1.e-2_kr
   real(kr),parameter::wfd=6.e0_kr
   real(kr),parameter::rmxl=8.e0_kr

contains

   subroutine unresr
   !--------------------------------------------------------------------
   !
   ! compute unresolved resonance cross-sections
   !
   ! The method of ETOX is used to compute self-shielded
   ! unresolved resonance cross-sections on the energy grid of
   ! the unresolved parameters.  Subsequent interpolation is
   ! to be on the cross-sections and not on the parameters.
   ! Additional energy grid points are added at quarter lethargy
   ! intervals if only three or fewer grid points are found.
   ! The accurate Hwang quadrature set is used for the integrals.
   !
   !---input specifications (free format)---------------------------
   !
   ! card 1
   !   nendf   unit for endf tape
   !   nin     unit for input pendf tape
   !   nout    unit for output pendf tape
   ! card 2
   !   matd    material to be processed
   !   ntemp   no. of temperatures (default=1)
   !   nsigz   no. of sigma zeroes (default=1)
   !   iprint  print option (0=min, 1=max) (default=0)
   !   iurm    method for the self-shielded cross sections
   !           (default=0) (DLA, IAEA, 10 Dec 2026)
   !           0 = etox (LANL)
   !           1 = Laplace: exponential moments of the cross
   !               sections, GOE level statistics in each (l,J)
   !               sequence (Fredholm determinant), no sampling
   !           iurm=1 messages: energies where single-level totals
   !           below zero are present in the model and, with smin=0,
   !           points (energy, sigma0) where the t integral is cut at
   !           the minimum of its integrand (equivalent floor)
   !   smin    minimum total cross section, iurm=1 only (default=0.02)
   !           (DLA, IAEA, 11-13 Dec 2026), as purr smin, with the
   !           purr (LANL) rule that the elastic of each sample is not
   !           below 1e-6 b: the floor is raised to the total where
   !           the conditional mean of the elastic falls to 1e-6 b, and
   !           the part of the distribution of the total below it is
   !           put at the floor or at its mean non-elastic cross
   !           section (elastic >= 1e-6 b).
   !           smin > 0: fraction of min(sigma_t,inf, sigma_pot),
   !                     smin <= 0.1 (larger values reset to 0.1)
   !           smin < 0: value |smin| in barns, reduced at each
   !                     energy to min(sigma_t,inf, sigma_pot)/10
   !                     if larger
   !           smin = 0: no floor (t integral cut, see above)
   !   nbnd    probability tables in mt153 (format of purr), iurm=1
   !           only (default=0) (DLA, IAEA, 12-14 Dec 2026)
   !           0 = no tables
   !           2-6 = number of bands; one band more (nbnd+1, at most
   !               7) for the materials where the part of the total at
   !               the floor exceeds 1% at some energy: the floor has a
   !               band of its own, as the first bin of purr.  Rational
   !               gauss quadrature of <1/(sigt+s0)>: exact at
   !               infinite dilution (sum p = 1, <sigx>) and at 2n-2
   !               conditions (values and derivatives) at sigma0 points
   !               in [sigma_t,inf/50, max(1e4,10 sigma_t,inf)]: first
   !               sigma_t,inf/50 and sigma_t,inf, then the others by
   !               the largest gap.  Bands not valid: fewer bands, the
   !               band of largest probability split to keep n
   !               (message), never less than two; no negative
   !               probabilities or partials (non-negative least
   !               squares).  Heating of each band from the partial
   !               kermas (mt301, 302, 318, 402) of the pendf, as purr.
   !   itab    sigma0 points of the fit of the tables (default=1)
   !           (DLA, IAEA, 14 Dec 2026)
   !           0 = the sigma0 of card 4 (the table reproduces them)
   !           1 = internal points relative to sigma_t,inf (1/50,
   !               1/15, 1/5, 1/2, 1, 2, 5, 10 times sigma_t,inf and
   !               max(1e4, 20 sigma_t,inf)), and 0.1 b as an extra
   !               point where sigma_t,inf/50 is above 0.13 b and the
   !               table has 5 bands or more (DLA, IAEA, 15 Dec 2026),
   !               not written in mt152, with priority for the sigma0 of
   !               card 4 inside the range (and near 0.1 b): tables
   !               good for Monte Carlo codes whatever the sigma0 of
   !               card 4.
   !           A dense grid of sigma0 is recommended, with at least 3-4
   !           values in [sigma_t,inf/50, 10 sigma_t,inf] (typically
   !           near sigma_t,inf and a few between) and 1e10 for the
   !           infinite dilution; a message gives the energies with no
   !           sigma0 of card 4 in that range.  No more than 10 sigma0
   !           values are recommended (the limit of many application
   !           codes); at most 30 with probability tables.
   !       card 2 is read as one line: the values after matd are
   !       optional also without a closing slash
   ! card 3
   !   temp    temperatures in Kelvin (including zero): those of the
   !           pendf tape, in its order, all or some of them (within
   !           1 K + t/10000); the others are not copied to nout
   ! card 4
   !   sigz    sigma zero values (including infinity)
   !       cards 2, 3, 4 must be input for each material desired
   !       matd=0/ terminates execution of unresr.
   ! checks (no input; DLA, IAEA, 10 Dec 2026): the energy-dependent
   ! parameters are interpolated with the INT law of the evaluation
   ! (it was forced to 2; purr uses it) and with the end interval
   ! outside their grid (the previous values were kept); l up to 4
   ! (ENDF-6 manual, Appendix D); degrees of freedom above 4 and more
   ! than 300 energies stop with an error.
   ! Messages (values unchanged): sigma0 plus the effective background
   ! <= 0; 1-yj or 1-yk <= 0.001; (<Gamma>+Delta)/D > 0.3 for a
   ! sequence with at least 5% of the largest strength gj*<Gn>/D
   ! (overlapping resonances: the etox method, which assumes isolated
   ! resonances, is not reliable at small sigma0; use purr);
   ! parameters outside their grid; negative or nan values.
   ! lssf=1, both methods (DLA, IAEA, 12 Dec 2026): file-3 total against its
   ! components, as purr: where no competitive reaction is open, a
   ! total above its components is set to their sum (as in the pendf
   ! tape) with the message "total xs greater than its components
   ! ... check evaluation file"; a total below them is reported.
   !
   !--------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso
   use endf   ! provides endf routines and variables
   use util   ! provides timer,error,openz,repoz,closz
   ! locals
   integer::i,it,nb,nw,iprint,ntemp,lrp,l,ie
   integer::ix,is,j,new,nx,nc,nd,newmat,ncds,mfd,mtd
   integer::k,nwd,lstart,nwds
   real(kr)::time,temz,za,awr,ez,dtot
   real(kr)::bkgz(4)
   character(60)::strng1,strng2
   character(160)::card2
   real(kr),dimension(:),allocatable::scr
   real(kr),dimension(:),allocatable::c,d
   real(kr),dimension(:),allocatable::eunr
   real(kr),dimension(:,:),allocatable::sb
   real(kr),dimension(:),allocatable::arry
   real(kr),dimension(:),allocatable::b
   real(kr),dimension(:),allocatable::temp
   real(kr),dimension(:),allocatable::sigz
   real(kr),dimension(:,:),allocatable::sigu
   ! probability tables (nbnd>=2) of the current temperature, and the
   ! total and partial heating on the unresolved grid (DLA, IAEA,
   ! 12 Dec 2026)
   real(kr),dimension(:),allocatable::t153
   real(kr),dimension(:,:,:),allocatable::uheat
   integer::nbin,nw153,new153,ihave,k0,nc153,nf1,nf2
   ! materials of the pendf tape to skip before each temperature
   ! (DLA, IAEA, 28 Dec 2026)
   integer,dimension(:),allocatable::nskip
   real(kr)::pfmx,efmx,s0all(40)
   logical::lw153
   ! 10000 before; largest need known 9882 words, JEFF-4.0 Eu-152 with
   ! l up to 2; l up to 5 needs about 3.5 times more
   ! (DLA, IAEA, 31 Dec 2026)
   integer,parameter::maxarry=40000

   !--initialize
   nscr=10
   nsh=0
   call timer(time)
   read(nsysi,*) nendf,nin,nout
   if (nin.lt.0.and.nout.gt.0) call error('unresr',&
      'mode conversion between nin and nout not allowed.',' ')
   if (nin.gt.0.and.nout.lt.0) call error('unresr',&
      'mode conversion between nin and nout not allowed.',' ')
   if (nin.lt.0) nscr=-nscr
   call openz(nendf,0)
   call openz(nin,0)
   call openz(nout,1)
   call openz(nscr,1)
   write(nsyso,'(/'' unresr...'',&
     &''calculation of unresolved resonance cross sections'',&
     &9x,f8.1,''s'')') time
   write(nsyse,'(/'' unresr...'',59x,f8.1,''s'')')  time
   allocate(scr(maxscr))
   write(nsyso,'(/&
     &'' unit for input endf tape ............. '',i10/&
     &'' unit for input pendf tape ............ '',i10/&
     &'' unit for output pendf tape ........... '',i10)')&
     nendf,nin,nout
   call uwtab
   call repoz(nin)
   call repoz(nendf)
   call repoz(nout)
   call tpidio(nin,nout,0,scr,nb,nw)
   call tpidio(nendf,0,0,scr,nb,nw)

   !--loop over requested materials
  110 continue
   iprint=0
   ntemp=1
   nsigz=1
   iurm=0
   smin=0.02e0_kr
   nbnd=0
   itab=1
   ! card 2 read as a line and closed with a slash, so that the new
   ! fifth value is optional also on cards without a slash
   ! (DLA, IAEA, 10 Dec 2026)
   read(nsysi,'(a)') card2
   i=len_trim(card2)
   card2(i+2:i+2)='/'
   read(card2,*) matd,ntemp,nsigz,iprint,iurm,smin,nbnd,itab
   if (matd.eq.0) go to 400
   if (iurm.ge.1.and.smin.gt.fmaxr) then
      write(strng1,'(''smin='',1p,e10.3,'' above 0.1'')') smin
      call mess('unresr',strng1,'reset to 0.1 (fraction of sigma_ref)')
      smin=fmaxr
   endif
   if (iurm.lt.0.or.iurm.gt.1) call error('unresr',&
     'illegal iurm (0 etox, 1 Laplace)',' ')
   ! probability tables (DLA, IAEA, 14 Dec 2026)
   if (nbnd.eq.1.or.nbnd.lt.0.or.nbnd.gt.mxbnd-1) call error('unresr',&
     'illegal nbnd (0 no tables, 2-6 bands)',' ')
   if (nbnd.ge.2.and.iurm.ne.1) call error('unresr',&
     'probability tables (nbnd>=2) need iurm=1',' ')
   if (itab.lt.0.or.itab.gt.1) call error('unresr',&
     'illegal itab (0 sigma0 of card 4, 1 internal points)',' ')
   ltab=nbnd.ge.2
   if (ltab.and.nsigz.gt.30) call error('unresr',&
     'at most 30 sigma0 with probability tables',' ')
   if (allocated(temp)) then
      deallocate(temp)
      deallocate(sigz)
      deallocate(sigu)
   endif
   allocate(temp(ntemp))
   allocate(sigz(nsigz))
   allocate(sigu(5,nsigz))
   ! moments for the probability tables (DLA, IAEA, 12 Dec 2026)
   if (allocated(umom)) deallocate(umom)
   if (ltab) allocate(umom(10,nsigz+1+nzin))
   tfre=1.e-2_kr
   if (ltab) tfre=1.e-4_kr
   read(nsysi,*) (temp(i),i=1,ntemp)
   read(nsysi,*) (sigz(i),i=1,nsigz)
   write(nsyso,'(/&
     &'' temperatures ......................... '',1p,e10.3/&
     &(40x,e10.3))') (temp(i),i=1,ntemp)
   write(nsyso,'(&
     &'' sigma zero values .................... '',1p,e10.3/&
     &(40x,e10.3))') (sigz(i),i=1,nsigz)
   write(nsyso,'(&
     &'' print option (0 min., 1 max.) ........ '',i10)') iprint
   write(nsyso,'(&
     &'' method (0 etox, 1 Laplace) ........... '',i10)') iurm
   if (iurm.ge.1) write(nsyso,'(&
     &'' minimum total (smin) ................. '',1p,e10.3)') smin
   if (iurm.ge.1) write(nsyso,'(&
     &'' probability table bands (0 none, 2-6)  '',i10/&
     &'' table fit (0 card 4 sigma0, 1 intern.) '',i10)') nbnd,itab
   ! meaning of iurm, printed after the input listing
   ! (DLA, IAEA, 10 Dec 2026)
   if (iurm.eq.0) then
      write(nsyso,'(/'' notes on the input options:''/&
        &''   iurm=0: etox method (as LANL)'')')
   else
      write(nsyso,'(/'' notes on the input options:''/&
        &''   iurm=1: Laplace method. The bondarenko cross sections''/&
        &''   are computed from the exponential moments of the''/&
        &''   cross sections, <exp(-t sigt)> and <sigx exp(-t sigt)>,''/&
        &''   integrated over t with weight exp(-sigma0 t). Each (l,J)''/&
        &''   sequence has Porter-Thomas widths, Doppler-broadened''/&
        &''   single-level profiles and GOE level positions (Fredholm''/&
        &''   determinant of the GOE kernel); no ladder sampling.'')')
      if (smin.ne.0) then
         write(nsyso,'(&
           &''   smin: floor of the total cross section, as purr. It''/&
           &''   is found from the saddle point ts of the transform''/&
           &''   (tilted mean of the total equal to the floor, gaussian''/&
           &''   tilted distribution around it), so that only t<=ts is''/&
           &''   used; beyond ts the transform is dominated by the''/&
           &''   single-level totals below zero (interference minima).''/&
           &''   As purr (LANL rule), the elastic of each sample is not''/&
           &''   below 1e-6 b: the floor is raised to the total where''/&
           &''   the conditional mean of the elastic falls to 1e-6 b,''/&
           &''   and the part of the distribution below it is put at''/&
           &''   the floor or at its mean non-elastic cross section,''/&
           &''   with the elastic the rest. Messages give the energies''/&
           &''   concerned.'')')
         if (smin.gt.0) then
            write(nsyso,'(&
              &''   smin>0: total not below smin*min(sigma_t,inf,''/&
              &''   sigma_pot)'')')
         else
            write(nsyso,'(&
              &''   smin<0: total not below |smin| barns (at most''/&
              &''   min(sigma_t,inf, sigma_pot)/10)'')')
         endif
      else
         write(nsyso,'(&
           &''   smin=0: no floor. Where the single-level total is below''/&
           &''   zero (interference minima) the t integral is cut at the''/&
           &''   minimum of its integrand (equivalent to a floor); a''/&
           &''   message gives the points concerned. Where those totals''/&
           &''   are present but do not dominate (T(t) grows only beyond''/&
           &''   the range needed for a sigma0), they are kept in the''/&
           &''   averages; a message gives the energies concerned.'')')
      endif
      if (ltab) then
         write(nsyso,'(&
           &''   nbnd='',i1,'': probability tables of '',i1,'' bands in''/&
           &''   mt153 (format of purr; '',i1,'' bands for the materials''/&
           &''   where the part of the total at the floor exceeds 1% at''/&
           &''   some energy: the floor has a band of its own, as the''/&
           &''   first bin of purr). Rational gauss quadrature of''/&
           &''   <1/(sigt+s0)>: exact at infinite dilution and at 2n-2''/&
           &''   conditions (values and derivatives) at sigma0 points''/&
           &''   in [sigma_t,inf/50, max(1e4,10 sigma_t,inf)], first''/&
           &''   sigma_t,inf/50 and sigma_t,inf. No negative''/&
           &''   probabilities or partials; never less than two bands.''/&
           &''   Heating of each band from the partial kermas of the''/&
           &''   pendf, as purr. Messages where fewer bands are''/&
           &''   possible (the band of largest probability is split),''/&
           &''   where the partials follow from non-negative least''/&
           &''   squares, or where the table differs from mt152 at the''/&
           &''   sigma0 of card 4 by more than 0.1%.'')')&
           nbnd,nbnd,min(nbnd+1,mxbnd)
         if (itab.eq.1) then
            write(nsyso,'(&
              &''   itab=1: the tables are fitted at internal sigma0''/&
              &''   points relative to sigma_t,inf (1/50, 1/15, 1/5,''/&
              &''   1/2, 1, 2, 5, 10 times, and max(1e4, 20 times)),''/&
              &''   and 0.1 b as an extra point where sigma_t,inf/50''/&
              &''   is above 0.13 b and the table has 5 bands or more''/&
              &''   (not the floor band), not written in mt152, with''/&
              &''   priority for the sigma0 of card 4 inside the range''/&
              &''   (and near 0.1 b): good for Monte Carlo codes''/&
              &''   whatever the sigma0 of card 4.'')')
         else
            write(nsyso,'(&
              &''   itab=0: the tables are fitted at the sigma0 of''/&
              &''   card 4 (reproduced where they are in the range);''/&
              &''   elsewhere they are extrapolated.'')')
         endif
      endif
      write(nsyso,'(&
        &''   sigma0: a dense grid is recommended, with at least''/&
        &''   3-4 values in [sigma_t,inf/50, 10 sigma_t,inf] and 1e10''/&
        &''   for the infinite dilution (message for the energies''/&
        &''   with none); no more than 10 values are recommended''/&
        &''   (limit of many application codes).'')')
   endif

   !--find the requested temperatures on the pendf tape
   ! (DLA, IAEA, 28 Dec 2026)
   if (allocated(nskip)) deallocate(nskip)
   allocate(nskip(ntemp))
   nskip=0
   if (nin.ne.0) call fndtmp('unresr',matd,temp,ntemp,nskip,nin,scr)

   !--loop over requested temperatures
   do 320 it=1,ntemp
   temz=temp(it)
   call timer(time)
   write(nsyso,'(/&
     &'' mat = '',i4,3x,'' temp = '',1p,e10.3,37x,0p,f8.1,''s'')')&
     matd,temz,time

   !--read resonance parameters from file 2 on endf tape.
   !--read background cross sections from file 3
   if (it.gt.1) go to 130
   nunr=0
   call findf(matd,1,451,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   lrp=l1h
   if (lrp.eq.0) go to 340
   call contio(nendf,0,0,scr,nb,nw)
   if (n1h.ne.0) then
      iverf=4
   else if (n2h.eq.0) then
      iverf=5
   else
      iverf=6
   endif
   call findf(matd,2,151,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   za=c1h
   awr=c2h
   allocate(eunr(maxeunr))
   allocate(arry(maxarry))
   call rdunf2(eunr,scr,arry,maxarry)
   if (nunr.eq.0) go to 350
   ! lssf=1: file 3 read also, for both methods: the total takes the
   ! file-3 cross section of the other reactions as background, as purr
   ! (DLA, IAEA, 11 Dec 2026); in NJOY2016 file 3 was skipped and etox
   ! took no background at all with lssf=1, leaving out of the total the
   ! other reactions (e.g. inelastic), which it keeps with lssf=0
   ! (DLA, IAEA, 12 Dec 2026)
   ! threshold for the competitive widths (DLA, IAEA, 28 Dec 2026)
   ethinl=thrinl(matd,nendf,scr)
   allocate(sb(nunr,4))
   call rdunf3(eunr,sb,nunr,scr)
   ! mt1 of the pendf tape, to check the total (lssf=0)
   ! (DLA, IAEA, 28 Dec 2026)
   if (allocated(tpnd)) deallocate(tpnd)
   allocate(tpnd(nunr))
   tpnd=0
   if (lssf.eq.0.and.nin.ne.0)&
     call pndtot(matd,nskip(1),nin,nunr,eunb,tpnd,scr)
   ! competitive reactions and flags of mt153, as purr (DLA, IAEA,
   ! 12 Dec 2026)
   call ucomp(eunr,sb,nunr,scr)
  130 continue
   nb=12+nsigz+nunr*(1+5*nsigz)
   allocate(b(nb))
   l=1
   b(l)=za
   b(l+1)=awr
   b(l+2)=lssf
   b(l+3)=0
   b(l+4)=0
   b(l+5)=intunr
   b(l+6)=temz
   b(l+7)=0
   b(l+8)=5
   b(l+9)=nsigz
   b(l+10)=nsigz+nunr*(1+5*nsigz)
   b(l+11)=nunr
   l=l+11
   ! store sigz into next nsigz location of a.
   do i=1,nsigz
      l=l+1
      b(l)=sigz(i)
   enddo

   !--probability tables (nbnd>=2): heating of the pendf tape for all
   !--temperatures, read once (DLA, IAEA, 12 Dec 2026)
   nbin=0
   lw153=.false.
   if (ltab.and.nin.ne.0.and.nout.ne.0) then
      lw153=.true.
      nbin=nbnd
      if (it.eq.1) then
         if (allocated(uheat)) deallocate(uheat)
         allocate(uheat(4,nunr,ntemp))
         uheat=0
         call urdheat(scr,uheat,eunr,nskip,ntemp,nunr,ihave)
         if (ihave.eq.0) call mess('unresr',&
           'no heating found on pendf','ur heating set to zero')
         if (ihave.eq.1) call mess('unresr',&
           'no partial heating xsecs found on pendf',&
           'ur heating will not selfshield')
      endif
      if (allocated(smom)) deallocate(smom,sfl,sbm,slfl,szi)
      allocate(smom(10,nsigz+1+nzin,nunr),sfl(6,nunr),sbm(nunr),&
        slfl(nunr),szi(nzin,nunr))
      nbred=0
      nbsp=0
      nbneg=0
      nb2=0
      nbfl=0
      nbchk=0
      dbchk=0
   endif

   !--compute unresolved resonance cross-sections
   !--for all grid points and values of sigma zero.
   if (it.eq.1) then
      nevt=0
      devt=0
      eevt=0
      npdt=0
      dpdt=0
      epdt=0
   endif
   nsgm=0
   nyjk=0
   nneg=0
   nsgr=0
   ngrd=0
   nrov=0
   rovg=0
   ncut=0
   nnsl=0
   nflr=0
   nsmr=0
   nflb=0
   nflz=0
   do ie=1,nunr
      ez=eunr(ie)
      l=l+1
      b(l)=ez
      if (lssf.le.0) then
         bkgz(1)=sb(ie,1)
         bkgz(2)=sb(ie,2)
         bkgz(3)=sb(ie,3)
         bkgz(4)=sb(ie,4)
      else
         ! lssf=1: file 3 is the entire dilute cross section; the other
         ! reactions (total - elastic - fission - capture, e.g.
         ! inelastic) are a background of the total, as purr, for both
         ! methods (DLA, IAEA, 11 Dec 2026; etox 12 Dec 2026: no
         ! background at all in NJOY2016)
         bkgz(1)=sb(ie,1)-sb(ie,2)-sb(ie,3)-sb(ie,4)
         if (bkgz(1).lt.1.e-6_kr) bkgz(1)=0
         bkgz(2)=0
         bkgz(3)=0
         bkgz(4)=0
      endif
      if (iprint.eq.1) write(nsyso,&
        '('' energy ='',1p,e12.4)') ez
      ieu=0
      if (lw153) ieu=ie
      call unresl(ez,temz,sigz,nsigz,bkgz,sigu,arry)
      !--mt1 of the evaluation against its reactions, and total of the
      !--tables against mt1 of the pendf tape, at the first temperature
      !--and with an infinite first sigma0 (DLA, IAEA, 28 Dec 2026)
      if (it.eq.1.and.sigz(1).ge.1.e8_kr.and.sigu(1,1).gt.0) then
         dtot=(tevl(ie)-sb(ie,1))/sigu(1,1)
         if (abs(dtot).gt.tolevt) nevt=nevt+1
         if (abs(dtot).gt.abs(devt)) then
            devt=dtot
            eevt=abs(ez)
         endif
         if (tpnd(ie).gt.0.and.ez.gt.0) then
            dtot=sigu(1,1)/tpnd(ie)-1
            if (abs(dtot).gt.tolevt) npdt=npdt+1
            if (abs(dtot).gt.abs(dpdt)) then
               dpdt=dtot
               epdt=ez
            endif
         endif
      endif
      do ix=1,5
         do is=1,nsigz
            l=l+1
            b(l)=sigfig(sigu(ix,is),7,0)
         enddo
         if (l.gt.nb)&
           call error('unresr','storage exceeded.',' ')
         if (iprint.eq.1) write(nsyso,'(1x,1p,8e11.3)')&
           (sigu(ix,j),j=1,nsigz)
      enddo
   enddo
   !--mt1 of the evaluation that is not the sum of its reactions (0.1 %
   !--of the dilute total); lssf=0: dilute total of the tables against
   !--mt1 of the pendf tape (check only) (DLA, IAEA, 28 Dec 2026)
   if (nevt.gt.0.and.it.eq.1) then
      write(strng1,'(''mt1 of file 3 is not the sum of its reactions at'',&
        &i5,'' e'')') nevt
      write(strng2,'(''up to'',f8.2,'' % of the total at e='',1p,e10.3,&
        &'': sum used'')') 100*devt,eevt
      call mess('unresr',strng1,strng2)
   endif
   if (npdt.gt.0.and.it.eq.1) then
      write(strng1,'(''lssf=0: total differs from mt1 of the pendf at'',&
        &i5,'' e'')') npdt
      write(strng2,'(''up to'',f8.2,'' % at e='',1p,e10.3,&
        &'': check the pendf tape'')') 100*dpdt,epdt
      call mess('unresr',strng1,strng2)
   endif
   !--competitive width above zero below the inelastic threshold: used
   !--as given (DLA, IAEA, 28 Dec 2026)
   if (egxlow.gt.0.and.it.eq.1) then
      write(strng2,'(''from e='',1p,e11.4,'' (threshold'',e11.4,&
        &''): used as given'')') egxlow,ethinl
      call mess('unresr',&
        'competitive width > 0 below the inelastic threshold',strng2)
   endif
   ! probability tables (cross sections; heating and factors with
   ! lssf=1 at output): one band more for the whole material (at most
   ! mxbnd) where the floor has a band of its own at some energy, as
   ! purr (floor above 0.1%), so that the other bands keep the number
   ! requested (DLA, IAEA, 12-13 Dec 2026)
   if (lw153) then
      ! largest probability of the floor, energies above 0.1% (floor
      ! band possible) and above 1% (one band more)
      pfmx=0
      efmx=0
      nf1=0
      nf2=0
      do ie=1,nunr
         if (slfl(ie)) then
            if (sfl(1,ie).gt.pfmx) then
               pfmx=sfl(1,ie)
               efmx=eunr(ie)
            endif
            if (sfl(1,ie).gt.1.e-3_kr) nf1=nf1+1
            if (sfl(1,ie).gt.fmore) nf2=nf2+1
         endif
      enddo
      if (nf1.gt.0) then
         write(strng1,'(''floor: max probability'',1p,e10.3,&
           &'' at e='',e10.3)') pfmx,efmx
         write(strng2,'(i4,'' e above 0.1% (floor band),'',i4,&
           &'' above 1%'')') nf1,nf2
         call mess('unresr',strng1,strng2)
      endif
      if (nf2.gt.0) then
         nbin=min(nbnd+1,mxbnd)
         write(strng1,'(i2,'' bands (nbnd+1): floor band, as purr'')')&
           nbin
         call mess('unresr',strng1,'floor above 1% at some energy')
      endif
      nw153=(1+6*nbin)*nunr
      if (allocated(t153)) deallocate(t153)
      allocate(t153(nw153))
      t153=0
      do ie=1,nunr
         umom=smom(:,:,ie)
         ufl=sfl(:,ie)
         lufl=slfl(ie)
         ! sigma0 of card 4, sdil and the internal points of this energy
         s0all(1:nsigz)=sigz(1:nsigz)
         s0all(nsigz+1)=sdil
         s0all(nsigz+2:nsigz+1+nzin)=szi(:,ie)
         call ulptab(eunr(ie),nbin,s0all,nsigz+1+nzin,nsigz,sbm(ie))
         k0=(ie-1)*(1+6*nbin)
         t153(k0+1)=eunr(ie)
         do i=1,5
            do j=1,nbin
               t153(k0+1+j+(i-1)*nbin)=utab(i,j)
            enddo
         enddo
      enddo
   endif
   ! etox validity messages (DLA, IAEA, 9 Dec 2026)
   call uchk(temz)
   if (lw153) call uptchk(temz)
   if (nin.eq.0) go to 310
   if (nout.eq.0) go to 310

   !--check for previous mt152 and, with the probability tables,
   !--mt153 (DLA, IAEA, 12 Dec 2026)
   new=1
   new153=1
   ! material of this temperature (DLA, IAEA, 28 Dec 2026)
   if (it.eq.1) call findf(matd,1,451,nin)
   call skipmt(nskip(it),nin,scr)
   call findf(matd,2,151,nin)
   call tosend(nin,0,0,scr)
   call contio(nin,0,0,scr,nb,nw)
   if (mth.eq.152) then
      new=0
      call tosend(nin,0,0,scr)
      call contio(nin,0,0,scr,nb,nw)
   endif
   if (mth.eq.153) new153=0
   if (.not.lw153) new153=0
   call findf(matd,1,451,nin)

   !--write new pendf tape
   call contio(nin,0,0,scr,nb,nw)
   if (iverf.lt.5) then
      nx=n2h
      if (nx.gt.0.and.new.gt.0) scr(6)=scr(6)+1
      if (nx.gt.0.and.new153.gt.0) scr(6)=scr(6)+1
   endif
   call contio(0,nout,0,scr,nb,nw)
   if (iverf.ge.5) call contio(nin,nout,0,scr,nb,nw)
   if (iverf.eq.6) call contio(nin,nout,0,scr,nb,nw)
   call hdatio(nin,0,0,scr,nb,nw)
   scr(1)=temz
   if (iverf.ge.5) then
      nx=n2h
      if (nx.gt.0.and.new.gt.0) scr(6)=scr(6)+1
      if (nx.gt.0.and.new153.gt.0) scr(6)=scr(6)+1
   endif
   call hdatio(0,nout,0,scr,nb,nw)
   do while (nb.ne.0)
      call moreio(nin,nout,0,scr,nb,nw)
   enddo
   nw=nx
   if (nw.ne.0) then
      nc=6*nx+12
      allocate(c(nc))
      nd=6*nx
      allocate(d(nd))
      call dictio(nin,0,0,d,nb,nw)
      j=0
      newmat=0
      ! cards of the new sections: head, list header and data (the
      ! head was not counted) (DLA, IAEA, 28 Dec 2026)
      ncds=3+(nint(b(11))-1)/6
      nc153=0
      if (lw153) nc153=3+((1+6*nbin)*nunr-1)/6
      ix=1
      do i=1,nw,6
         mfd=nint(d(i+2))
         mtd=nint(d(i+3))
         if (mfd.gt.2.or.mtd.eq.152) then
            if (newmat.le.0) then
               newmat=1
               c(j+1)=0
               c(j+2)=0
               c(j+3)=2
               c(j+4)=152
               c(j+5)=ncds
               c(j+6)=0
               if (new.gt.0) j=j+6
            endif
         endif
         do k=1,6
            c(k+j)=d(k+i-1)
         enddo
         ! entries of the sections that are replaced: new count (the
         ! one of reconr or of a previous run was kept)
         ! (DLA, IAEA, 28 Dec 2026)
         if (mfd.eq.2.and.mtd.eq.152) c(j+5)=ncds
         if (mfd.eq.2.and.mtd.eq.153.and.lw153) c(j+5)=nc153
         j=j+6
      enddo
      ! new mt153 after mt152 (DLA, IAEA, 12 Dec 2026)
      if (new153.gt.0) then
         do i=1,j,6
            if (nint(c(i+2)).eq.2.and.nint(c(i+3)).eq.152) then
               do k=j,i+6,-1
                  c(k+6)=c(k)
               enddo
               c(i+6)=0
               c(i+7)=0
               c(i+8)=2
               c(i+9)=153
               c(i+10)=nc153
               c(i+11)=0
               j=j+6
               exit
            endif
         enddo
      endif
      nwd=j/6
      call dictio(0,nout,0,c,nb,nwd)
      deallocate(d)
      deallocate(c)
   endif
   ! copy through file 2, mt 151
   call tofend(nin,nout,0,scr)
   call tosend(nin,nout,0,scr)
   if (new.eq.0) call tosend(nin,0,0,scr)
   ! previous mt153 replaced by the new one (DLA, IAEA, 12 Dec 2026)
   if (lw153.and.new153.eq.0) call tosend(nin,0,0,scr)
   ! write new mt on output tape
   math=matd
   mfh=2
   mth=152
   call contio(0,nout,0,b,nb,nw)
   lstart=7
   nwds=l-6
   nw=nwds
   if (nw.gt.npage+6) nw=npage+6
   call listio(0,nout,0,b(lstart),nb,nw)
  210 continue
   lstart=lstart+nw
   nwds=nwds-nw
   nw=nwds
   if (nw.gt.npage) nw=npage
   if (nb.eq.0) go to 220
   call moreio(0,nout,0,b(lstart),nb,nw)
   go to 210
  220 continue
   call asend(nout,0)
   ! new mt153: probability tables (DLA, IAEA, 12 Dec 2026)
   if (lw153) call wr153(t153,nbin,nunr,uheat(:,:,it),ihave,temz,za,awr)
   ! copy file end card and rest of material
   call tomend(nin,nout,0,scr)

   !--write report of calculation
  310 continue
   call timer(time)
   write(nsyso,'('' generated cross sections at '',i3,&
     &'' points'',30x,f8.1,''s'')') nunr,time
   deallocate(b)
  320 continue
   if (allocated(sb)) deallocate(sb)
   deallocate(arry)
   deallocate(eunr)
   go to 110

   !--mat has no resonance parameters. copy as is to nout.
  340 continue
   write(strng1,&
     '(''mat'',i5,'' has no resonance parameters'')') matd
   write(strng2,'(''copy as is to nout'')')
   call mess('unresr',strng1,strng2)
   go to 355

   !--mat has no unresolved.  copy as is to nout
  350 continue
   write(strng1,&
     '(''mat'',i5,'' has no unresolved parameters'')') matd
   write(strng2,'(''copy as is to nout'')')
   call mess('unresr',strng1,strng2)
  355 continue
   call findf(matd,1,451,nin)
    it=0
  360 continue
   call skipmt(nskip(it+1),nin,scr)
   call contio(nin,0,0,scr,nb,nw)
   if (math.ne.matd) go to 110
   call contio(0,nout,0,scr,nb,nw)
   call tomend(nin,nout,0,scr)
   it=it+1
   if (it.lt.ntemp) go to 360
   if (allocated(eunr)) deallocate(eunr)
   if (allocated(arry)) deallocate(arry)
   go to 110

   !--finished with unresr.
  400 continue
   call atend(nout,0)
   call repoz(nout)
   call repoz(nin)
   call repoz(nendf)
   call closz(nendf)
   call closz(nin)
   call closz(nout)
   call closz(nscr)
   if (allocated(temp)) then
      deallocate(temp)
      deallocate(sigz)
      deallocate(sigu)
   endif
   if (allocated(tempu)) deallocate(tempu)
   call timer(time)
   write(nsyso,'(/69x,f8.1,''s''/&
     &1x,7(''**********''),''*******'')') time
   return
   end subroutine unresr

   subroutine rdunf2(eunr,scr,arry,jx)
   !--------------------------------------------------------------------
   ! Read and/or copy unresolved resonance parameters from file 2.
   !--------------------------------------------------------------------
   use endf ! provides endf routines and variables
   use util ! provides error,mess,sigfig
   ! externals
   integer::jx
   real(kr)::eunr(*)
   real(kr)::scr(*)
   real(kr)::arry(*)

   ! internals
   integer::indep,nis,inow,is,nb,nw,lfw,ner,ier,lru,lrf,nls,l
   integer::njs,j,mode,ll,jnow,n,i,ne,inow1,ir,k,ist,loc
   integer::ii,jj,iovlp,lim
   real(kr)::elr,ehr,abn,el,eh,et,spi,ay,awri,enow,elast,enext
   real(kr)::enut,en
   character(60)::strng
   integer,parameter::ngridu=78
   real(kr),dimension(78)::egridu=(/&
     1.0e1_kr,1.25e1_kr,1.5e1_kr,1.7e1_kr,2.0e1_kr,2.5e1_kr,3.0e1_kr,&
     3.5e1_kr,4.0e1_kr,5.0e1_kr,6.0e1_kr,7.2e1_kr,8.5e1_kr,1.0e2_kr,&
     1.25e2_kr,1.5e2_kr,1.7e2_kr,2.0e2_kr,2.5e2_kr,3.0e2_kr,3.5e2_kr,&
     4.0e2_kr,5.0e2_kr,6.0e2_kr,7.2e2_kr,8.5e2_kr,1.0e3_kr,1.25e3_kr,&
     1.5e3_kr,1.7e3_kr,2.0e3_kr,2.5e3_kr,3.0e3_kr,3.5e3_kr,4.0e3_kr,&
     5.0e3_kr,6.0e3_kr,7.2e3_kr,8.5e3_kr,1.0e4_kr,1.25e4_kr,1.5e4_kr,&
     1.7e4_kr,2.0e4_kr,2.5e4_kr,3.0e4_kr,3.5e4_kr,4.0e4_kr,5.0e4_kr,&
     6.0e4_kr,7.2e4_kr,8.5e4_kr,1.0e5_kr,1.25e5_kr,1.5e5_kr,1.7e5_kr,&
     2.0e5_kr,2.5e5_kr,3.0e5_kr,3.5e5_kr,4.0e5_kr,5.0e5_kr,6.0e5_kr,&
     7.2e5_kr,8.5e5_kr,1.e6_kr,1.25e6_kr,1.5e6_kr,1.7e6_kr,2.0e6_kr,&
     2.5e6_kr,3.0e6_kr,3.5e6_kr,4.0e6_kr,5.0e6_kr,6.0e6_kr,7.2e6_kr,&
     8.5e6_kr/)
   real(kr),parameter::wide=1.26e0_kr
   integer,parameter::n150=150
   ! top of the densification of the energy grid: 5 MeV as purr (it was
   ! 1 MeV: unresolved ranges above 1 MeV kept only the energies of the
   ! evaluation, e.g. FENDL-3.2d Fe-58, 2 energies against 13 in purr)
   ! (DLA, IAEA, 11 Dec 2026)
   real(kr),parameter::etop=5.e6_kr
   real(kr),parameter::small=1.e-12_kr
   real(kr),parameter::step=1.01e0_kr
   real(kr),parameter::zero=0

   !--initialize
   indep=0
   elr=0
   ehr=etop
   nunr=1
   eunr(1)=etop

   !--head card read in calling program
   nis=n1h
   nsect=0
   inow=1

   !--loop over isotopes
   do 300 is=1,nis
   call contio(nendf,0,0,scr,nb,nw)
   abn=c2h
   lfw=l2h
   ner=n1h
   ier=0

   !--loop over all energy ranges
  110 continue
   call contio(nendf,0,0,scr,nb,nw)
   ier=ier+1
   el=sigfig(c1h,7,0)
   eh=sigfig(c2h,7,0)
   lru=l1h
   lrf=l2h
   nro=n1h
   naps=n2h
   if (lru.eq.2) go to 140
   if (eh.gt.elr) elr=eh

   !--read through this sub-section
   ! energy-dependent scattering radius of a resolved range: the table
   ! was not skipped (DLA, IAEA, 28 Dec 2026)
   if (nro.ne.0) then
      call tab1io(nendf,0,0,scr,nb,nw)
      do while (nb.ne.0)
         call moreio(nendf,0,0,scr,nb,nw)
      enddo
   endif
   call contio(nendf,0,0,scr,nb,nw)
   nls=n1h
   if (lrf.eq.4.or.lrf.eq.7) then
      call listio(nendf,0,0,scr,nb,nw)
      do while (nb.ne.0)
         call moreio(nendf,0,0,scr,nb,nw)
      enddo
   endif
   do l=1,nls
      if (lrf.ne.4) then
         call listio(nendf,0,0,scr,nb,nw)
         do while (nb.ne.0)
            call moreio(nendf,0,0,scr,nb,nw)
         enddo
         if (lrf.eq.7) then
            call listio(nendf,0,0,scr,nb,nw)
            do while (nb.ne.0)
               call moreio(nendf,0,0,scr,nb,nw)
            enddo
         endif
      else
         call contio(nendf,0,0,scr,nb,nw)
            njs=n1h
         do j=1,njs
            call listio(nendf,0,0,scr,nb,nw)
            do while (nb.ne.0)
            call moreio(nendf,0,0,scr,nb,nw)
            enddo
         enddo
      endif
   enddo
   if (ier.lt.ner) go to 110
   go to 300

   !--read and copy unresolved resonance parameters
  140 continue
   nsect=nsect+1
   isot(nsect)=is
   abnt(nsect)=abn
   elt(nsect)=el
   eht(nsect)=eh
   mode=lrf+4*(lru-1)
   modet(nsect)=mode
   ibaset(nsect)=inow
   if (eh.lt.ehr) ehr=eh
   ! add el and eh to list of nodes
   ! shade nodes around discontinuities
   et=sigfig(el,7,-1)
   call ilist(et,eunr,nunr)
   et=sigfig(el,7,+1)
   call ilist(et,eunr,nunr)
   et=sigfig(eh,7,-1)
   call ilist(et,eunr,nunr)
   et=sigfig(eh,7,+1)
   call ilist(et,eunr,nunr)

   ! if present, read and store the energy-dependent
   ! scattering radius tab1 data.
   if (nro.eq.1) then
      call tab1io(nendf,0,0,arry(inow),nb,nw)
      jj=inow+nw
      do while (nb.ne.0)
         call moreio(nendf,0,0,arry(jj),nb,nw)
         jj=jj+nw
         if (jj.gt.jx) then
            call error('rdunf2','storage in a exceeded',' ')
         endif
      enddo
      inow=jj
   endif

   !--branch to specified representation
   if (lrf.eq.2) go to 250
   intunr=2
   if (lfw.eq.1) go to 190

   !--all parameters independent of energy
   call contio(nendf,0,0,scr,nb,nw)
   spi=c1h
   ay=c2h
   lssf=l1h
   nls=n1h
   ! loop over l states
   do l=1,nls
      call listio(nendf,0,0,scr,nb,nw)
      loc=1+nw
      do while (nb.ne.0)
         if (loc+npage.gt.maxscr) call error('rdunf2',&
           'table too long for scr','increase maxscr')
         call moreio(nendf,0,0,scr(loc),nb,nw)
         loc=loc+nw
      enddo
      awri=c1h
      ll=l1h
      njs=n2h
      call ckarr(inow+8+5*njs,jx)
      if (l.eq.1) then
         arry(inow)=awri
         arry(inow+1)=ay
         arry(inow+2)=spi
         arry(inow+3)=lfw
         arry(inow+4)=nls
         arry(inow+5)=0
         inow=inow+6
      endif
      arry(inow)=njs
      arry(inow+1)=ll
      inow=inow+2
      jnow=6
      do n=1,njs
         do i=1,5
            arry(inow)=scr(jnow+i)
            inow=inow+1
         enddo
         jnow=jnow+6
      enddo
   enddo
   if (inow.gt.jx) call error('rdunf2','storage exceeded.',' ')
   indep=1
   go to 290

   !--fission widths energy dependent
  190 continue
   call listio(nendf,0,0,scr,nb,nw)
   spi=c1h
   ay=c2h
   lssf=l1h
   ne=n1h
   nls=n2h
   call ckarr(inow+6+ne,jx)
   arry(inow+1)=ay
   arry(inow+2)=spi
   arry(inow+3)=lfw
   arry(inow+4)=nls
   arry(inow+5)=ne
   ! store fission width energy points
   inow1=inow+5
   do i=1,ne
      enow=sigfig(scr(i+6),7,0)
      arry(inow1+i)=enow
      ! add to list of energy nodes
      if (i.gt.1.and.i.le.ne) then
         call ilist(enow,eunr,nunr)
      endif
   enddo
   ! last energy below eh beyond the 7-digit precision of the file
   ! (FENDL-3.2d La-138: 7.184429+4 and eh=7.184430+4; the end interval
   ! is used above it, as in purr) (DLA, IAEA, 11 Dec 2026)
   if (enow.lt.eh*(1-1.e-6_kr)) then
      write(strng,&
        '(''between'',1p,e12.4,'' and'',1p,e12.4,'' eV'')') enow, eh
      call error('rdunf2','energy dependent data undefined',strng)
   endif
   ! loop over l states
   do l=1,nls
      call contio(nendf,0,0,scr,nb,nw)
      if (l.eq.1) then
         arry(inow)=c1h
         inow=inow+6+ne
      endif
      njs=n1h
      call ckarr(inow+2+njs*(6+ne),jx)
      arry(inow)=njs
      arry(inow+1)=l1h
      inow=inow+2
      ! loop over j states
      do j=1,njs
         call listio(nendf,0,0,scr,nb,nw)
         ne=n1h-6
         arry(inow)=l2h
         ! store parameters
         do ir=1,5
            arry(inow+ir)=scr(6+ir)
         enddo
         inow1=inow+5
         ! store fission widths
         do k=1,ne
            arry(k+inow1)=scr(k+12)
         enddo
         inow=inow+6+ne
      enddo
   enddo
   if (inow.gt.jx) call error('rdunf2','storage exceeded.',' ')
   go to 290

   !--all parameters energy dependent
  250 continue
   ist=inow
   ! first cont record
   call contio(nendf,0,0,scr,nb,nw)
   lssf=l1h
   nls=n1h
   call ckarr(inow+4,jx)
   arry(inow+1)=c2h
   arry(inow+2)=c1h
   arry(inow+3)=n1h
   inow=inow+4
   ! loop over l states
   do l=1,nls
      call contio(nendf,0,0,scr,nb,nw)
      if (l.eq.1) arry(ist)=c1h
      njs=n1h
      arry(inow)=njs
      arry(inow+1)=l1h
      inow=inow+2
      ! loop over j states
      do j=1,njs
         call listio(nendf,0,0,scr,nb,nw)
         loc=1+nw
         do while (nb.ne.0)
            if (loc+npage.gt.maxscr) call error('rdunf2',&
              'table too long for scr','increase maxscr')
            call moreio(nendf,0,0,scr(loc),nb,nw)
            loc=loc+nw
         enddo
         ne=n2h
         call ckarr(inow+9+6*ne,jx)
         arry(inow)=c1h
         arry(inow+1)=l1h
         intunr=l1h
         arry(inow+2)=ne
         ! store numbers of degrees of freedom
         do k=3,6
            arry(k+inow)=scr(k+6)
         enddo
         inow=inow+7
         jnow=12
         ! store parameters
         do n=1,ne
            do k=1,6
               ! a zero competitive (k=3) or fission width stays zero
               ! (terpgx, terp1); 1e-12 before (DLA, IAEA, 28 Dec 2026)
               if (scr(jnow+k).le.zero) then
                  scr(jnow+k)=small
                  if (k.eq.3.or.k.eq.6) scr(jnow+k)=0
               endif
               arry(inow+k-1)=scr(jnow+k)
            enddo
            inow=inow+6
            ! add to list of energy nodes
            enow=sigfig(scr(jnow+1),7,0)
            if (n.ne.1.and.n.ne.ne.and.l.eq.1.and.j.eq.1) then
               call ilist(enow,eunr,nunr)
            endif
            jnow=jnow+6
         enddo
         ! last energy below eh beyond the 7-digit precision of the
         ! file (see above) (DLA, IAEA, 11 Dec 2026)
         if (enow.lt.eh*(1-1.e-6_kr)) then
            write(strng,&
              '(''between'',1p,e12.4,'' and'',1p,e12.4,'' eV'')') enow, eh
            call error('rdunf2','energy dependent data undefined',strng)
         endif
      enddo
   enddo
   if (inow.gt.jx) call error('rdunf2','storage exceeded.',' ')

   !--continue loop over isotopes and energy ranges
  290 continue
   if (ier.lt.ner) go to 110
  300 continue
   nunr=nunr-1
   if (nunr.eq.0) return

   !--add extra nodes if needed
   !--remove first and last energy nodes
   !--flag resolved-unresolved overlap energies
   nunr=nunr+1
   i=1
   elast=eunr(2)
  350 continue
   i=i+1
   enext=eunr(i+1)
   if (enext.ge.etop) go to 380
   if (enext.lt.wide*elast.and.indep.eq.0) go to 370
   et=elast
  360 continue
   do 362 ii=1,ngridu
   enut=egridu(ii)
   if (enut.gt.step*et) go to 363
  362 continue
   enut=enext
  363 continue
   et=enut
   if (et.ge.enext) go to 370
   call ilist(et,eunr,nunr)
   i=i+1
   go to 360
  370 continue
   elast=eunr(i+1)
   go to 350
  380 continue
   iovlp=0
   lim=nunr-1
   nunr=0
   en=0
   do i=2,lim
      et=eunr(i)
      if (et.ge.en) then
         if (et.lt.elr) et=-et
         if (et.lt.zero) iovlp=1
         nunr=nunr+1
         eunr(nunr)=et
         en=sigfig(abs(et),7,2)
      endif
   enddo
   nunr=nunr-1
   if (iovlp.eq.1) call mess('rdunf2',&
     'resolved-unresolved overlap energies',&
     'marked with minus signs.')
   if (eunr(nunr).gt.ehr) then
      write(strng,&
        '(''unresolved-smooth overlap above e='',1p,e12.4)') ehr
      call mess('rdunf2',strng,' ')
   endif
   return
   end subroutine rdunf2

   subroutine ckarr(last,jx)
   !--------------------------------------------------------------------
   ! Stop before the last word needed is beyond the storage of the
   ! unresolved parameters (the check was made after writing), as
   ! ckarry in purr (DLA, IAEA, 31 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::last,jx
   ! internals
   character(60)::strng

   if (last.gt.jx) then
      write(strng,'(''increase maxarry to more than'',i8)') last
      call error('rdunf2','storage exceeded',strng)
   endif
   return
   end subroutine ckarr

   subroutine ilist(e,elist,nlist)
   !--------------------------------------------------------------------
   ! Insert a new energy into a list of enegies in ascending order.
   ! Omit duplicate values.  Initial list must be primed with one
   ! energy larger than any others to be added.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nlist
   real(kr)::e,elist(*)
   ! internals
   integer::jl,i,j

   !--the list is eunr (maxeunr values): check before inserting
   !--(DLA, IAEA, 10 Dec 2026)
   if (nlist.ge.maxeunr) call error('ilist',&
     'too many unresolved energies','increase maxeunr')
   jl=0
   do 110 i=1,nlist
   if (e.gt.elist(i)) go to 110
   if (e.eq.elist(i)) go to 130
   jl=nlist-i+1
   do j=1,jl
      elist(nlist-j+2)=elist(nlist-j+1)
   enddo
   elist(i)=e
   go to 130
  110 continue
   jl=1
   elist(nlist+1)=e
  130 continue
   if (jl.gt.0) nlist=nlist+1
   return
   end subroutine ilist

   subroutine rdunf3(eunr,sb,nunr,scr)
   !--------------------------------------------------------------------
   ! Read unresolved region background cross sections from file 3.
   ! Compute the background cross sections on the unresolved
   ! energy grid and store for use in unresl.
   ! The total is the sum of the reactions of file 3, as in mf3/mt1 of
   ! the pendf tape (sumbkg, the same for reconr and purr).  It was mt1
   ! of the evaluation, and the competitive reactions its difference
   ! with the elastic, fission and capture (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   use endf ! provides sumbkg

   ! external
   integer::nunr
   real(kr)::eunr(nunr),sb(nunr,4),scr(*)
   ! internals
   integer::ie
   real(kr),dimension(:,:),allocatable::bk5
   real(kr),parameter::up=1.00001e0_kr
   real(kr),parameter::dn=0.99999e0_kr

   if (allocated(eunb)) deallocate(eunb,tevl)
   allocate(eunb(nunr))
   allocate(tevl(nunr))
   allocate(bk5(5,nunr))
   do ie=1,nunr
      eunb(ie)=abs(eunr(ie))
   enddo
   eunb(1)=up*eunb(1)
   eunb(nunr)=dn*eunb(nunr)
   call sumbkg(matd,nendf,nunr,eunb,bk5,scr)
   do ie=1,nunr
      sb(ie,1)=bk5(1,ie)+bk5(2,ie)+bk5(3,ie)+bk5(4,ie)
      sb(ie,2)=bk5(2,ie)
      sb(ie,3)=bk5(3,ie)
      sb(ie,4)=bk5(4,ie)
      tevl(ie)=bk5(5,ie)
   enddo
   deallocate(bk5)
   return
   end subroutine rdunf3

   subroutine ucomp(eunr,sb,nunr,scr)
   !--------------------------------------------------------------------
   ! Competitive reactions in the unresolved range, as purr (rdf3un)
   ! (DLA, IAEA, 12 Dec 2026), from the reactions of file 3 other than
   ! 1, 2, 3, 18, 19, 102 (not the redundant sums) with threshold below
   ! the top of the unresolved range:
   ! first energy where the other reactions of file 3 are positive
   ! (ecomp), and the competition flags of mt153 (iinel, iabso): -1 no
   ! competition, the mt if only one reaction, 4 (inelastic) or 0
   ! (absorption) if more than one.
   !--------------------------------------------------------------------
   use mainio ! provides nsyso
   use endf ! provides contio,gety1,findf
   ! externals
   integer::nunr
   real(kr)::eunr(nunr),sb(nunr,4),scr(*)
   ! internals
   integer::nb,nw,idis,ie,icx,k,nthr
   real(kr)::e,enext,y,sigx
   integer,parameter::mxthr=200
   integer::mthr(mxthr)
   real(kr)::ethr(mxthr)
   real(kr),parameter::up=1.00001e0_kr
   real(kr),parameter::small=1.e-5_kr

   !--competitive reactions: thresholds of file 3 (same reactions as
   !--purr: not the redundant sums, not 18, 19, 102)
   nthr=0
   call findf(matd,3,1,nendf)
   call contio(nendf,0,0,scr,nb,nw)
   do while (mfh.eq.3.and.mth.le.891)
      if (mth.ge.4.and.mth.ne.18.and.mth.ne.19.and.mth.ne.102.and.&
        ((mth.lt.6).or.(mth.gt.10.and.mth.lt.12).or.&
        (mth.gt.15.and.mth.lt.43).or.(mth.gt.43.and.mth.lt.46).or.&
        (mth.gt.49.and.mth.lt.92).or.(mth.gt.100.and.mth.lt.110).or.&
        (mth.gt.110.and.mth.lt.118).or.(mth.gt.150.and.mth.le.200).or.&
        mth.ge.600)) then
         ! threshold: first energy of the reaction
         e=0
         call gety1(e,enext,idis,y,nendf,scr)
         if (up*enext.lt.eunr(nunr)) then
            if (nthr.lt.mxthr) then
               nthr=nthr+1
               mthr(nthr)=mth
               ethr(nthr)=enext
            endif
         endif
      endif
      call tosend(nendf,0,0,scr)
      call contio(nendf,0,0,scr,nb,nw)
   enddo

   !--first energy with other reactions
   icx=0
   do ie=1,nunr
      sigx=sb(ie,1)-sb(ie,2)-sb(ie,3)-sb(ie,4)
      if (icx.eq.0.and.sigx.gt.small) icx=ie
   enddo
   ecomp=eunr(nunr)*2
   if (icx.gt.0) ecomp=eunr(icx)

   !--competition flags of mt153, as purr
   iinel=-1
   iabso=-1
   if (icx.gt.0) then
      do k=1,nthr
         if (mthr(k).gt.4) then
            if (mthr(k).ge.51.and.mthr(k).le.91) then
               if (iinel.lt.0) then
                  iinel=mthr(k)
               else
                  iinel=4
               endif
            else
               if (iabso.lt.0) then
                  iabso=mthr(k)
               else
                  iabso=0
               endif
            endif
         endif
      enddo
      if (ltab) write(nsyso,'(/'' competition starts at'',1p,e12.4/&
        &'' inelastic competition flag set to '',i3/&
        &'' absorption competition flag set to '',i3)') ecomp,iinel,iabso
   endif
   return
   end subroutine ucomp

   subroutine unresl(ee,tt,sig0,nsig0,sigbkg,sigu,arry)
   !--------------------------------------------------------------------
   ! Computes effective cross-sections in the
   ! unresolved region using the etox method.
   !--------------------------------------------------------------------
   use physics ! provides pi,bk,amassn,pmu,hbar,ev
   use util    ! provides error
   use endf    ! provides terpa
   ! externals
   integer::nsig0
   real(kr)::ee,tt,sig0(*),sigbkg(4),sigu(5,*),arry(*)
   ! internals
   integer,parameter::mxks=100
   ! overlap indicator and strength gj*<Gn>/D of each sequence
   ! (DLA, IAEA, 10 Dec 2026)
   real(kr)::rks(mxks),sks(mxks)
   ! parameters of each sequence for the Laplace method
   real(kr)::sqp(12,mxks)
   integer::ntempu,ispot,is,ks,i,isect,mode,inow,nls,lfw,nsq
   integer::ne,iest,itp,l,njs,ll,j,ifst,intl,int,is0,kx
   integer::mu,nu,lu,nqf,nqn,nqx,kf,kn,kl,iro,ip,ir,idx
   integer::kkx,ns,knm1,ksp,ix,im
   real(kr)::k,cwaven,c2,ac,e,spot,sint,abn,awri,ay,spi
   real(kr)::rat,aw,aa,e2,ab,rho,rhoc,vl,ps,aaa
   real(kr)::amux,gxx,amuf,dx,aj,amun,gnox,ggx,gfx,gj,gnx,d
   real(kr)::sigbt,s0u,sti,beta,xj,xk,ttj,yj,yk,ttt,rovmx,smx
   real(kr)::fact,term,term1,sigtr,enx
   real(kr)::del(3),yy(3),gg(5)
   real(kr),dimension(:,:,:),allocatable,save::sigf
   real(kr),dimension(:,:,:),allocatable,save::tj,tk,tl,t
   real(kr),dimension(:),allocatable,save::abns,sigm
   integer,parameter::nqp=10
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
   real(kr),parameter::rc1=.123e0_kr
   real(kr),parameter::rc2=.08e0_kr
   real(kr),parameter::third=.333333333e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1.e0_kr
   real(kr),parameter::small=1.e-8_kr
   real(kr),parameter::sgmn6=1.e-6_kr
   logical::lneg
   real(kr),parameter::tyjk=1.e-3_kr
   logical::noissue=.true.
   character(60)::strng1,strng2

   cwaven=sqrt(2*amassn*amu*ev)*1.e-12_kr/hbar

   !--initialize
   c2=bk
   ac=1
   e=abs(ee)
   ntempu=1
   if (allocated(tempu)) deallocate(tempu)
   allocate(tempu(ntempu))
   tempu(1)=tt
   if (tempu(1).lt.one) tempu(1)=one

   !--make a pass to compute the potential scattering cross section
   !--then a second pass to compute unresolved cross sections
   ispot=0
   spot=0
   sint=0
   if (allocated(sigf)) then
      deallocate(sigf)
      deallocate(sigm)
      deallocate(abns)
      deallocate(tj)
      deallocate(tk)
      deallocate(tl)
      deallocate(t)
   endif
   allocate(sigf(ntempu,nsig0,5))
   allocate(sigm(nsig0))
   allocate(t(4,nsig0,ntempu))
   go to 200
  110 continue
   !--use current value of ks to allocate remaining arrays
   allocate(abns(ks))
   allocate(tj(ks,nsig0,ntempu))
   allocate(tk(ks,nsig0,ntempu))
   allocate(tl(3*ks+1,nsig0,ntempu))
   sigbt=sigbkg(1)+spot+sint
   do is=1,nsig0
      sigm(is)=sigbt+sig0(is)
      if (sigm(is).lt.zero) then
         call mess('unresl', 'Negative background xs in urr may cause issues',&
                         &'Check the evaluation')
      endif
   enddo
   ispot=1

   !--find sections of resonance parameters which contribute
  200 continue
   ks=0
   do 210 i=1,nsect
   isect=i
   abn=abnt(i)
   if (e.lt.elt(i).or.e.gt.eht(i)) go to 210
   mode=modet(i)
   if (mode.lt.5.or.mode.gt.6) go to 210
   inow=ibaset(isect)

   !--retrieve nuclide information
   if (nro.eq.1) then
      iro=inow
      ip=2
      ir=1
      call terpa(ay,e,enx,idx,arry(iro),ip,ir)
      inow=inow+6+2*nint(arry(iro+4))+2*nint(arry(iro+5))
   else
      ay=arry(inow+1)
   endif
   awri=arry(inow)
   aaa=0
   if (naps.eq.2.and.nro.eq.1) aaa=arry(inow+1)
   spi=arry(inow+2)
   if (mode.eq.6) then
      nls=nint(arry(inow+3))
      inow=inow+4
   else
      lfw=nint(arry(inow+3))
      nls=nint(arry(inow+4))
      ne=nint(arry(inow+5))
      inow=inow+6
      if (lfw.ne.0) then
         ! save starting location for fission width energies
         iest=inow
         inow=inow+ne
      endif
   endif

   !--calculate nuclide dependent parameters
   rat=awri/(awri+1)
   aw=awri*amassn
   if (naps.eq.0) then
      aa=rc1*aw**third+rc2
   else if (naps.eq.1) then
      aa=ay
   else if (naps.eq.2.and.nro.eq.1) then
      aa=aaa
   else
      call error('unresl','illegal naps',' ')
   endif
   e2=sqrt(e)
   k=cwaven*rat*e2
   ab=4*pi/k**2
   rho=k*aa
   rhoc=k*ay
   do itp=1,ntempu
      del(itp)=2*e2*sqrt(tempu(itp)*c2/awri)
   enddo

   !--loop over all sequences(l,j) in this section
   do 240 l=1,nls
   njs=nint(arry(inow))
   ll=nint(arry(inow+1))

   !--calculate penetrability and phase shifts
   call unfac(ll,rho,rhoc,one,vl,ps)
   inow=inow+2
   do 250 j=1,njs

   !--retrieve parameters for this sequence
   ks=ks+1
   if (ks.gt.mxks) call error('unresl',&
                   'storage exceeded, increase mxks',' ')
   if (ispot.ne.0) abns(ks)=abn
   if (mode.ne.6) then
      amux=0
      gxx=0
      if (lfw.eq.0) then
         amuf=0
         dx=arry(inow)
         aj=arry(inow+1)
         amun=arry(inow+2)
         gnox=arry(inow+3)
         ggx=arry(inow+4)
         gfx=0
         inow=inow+5
      else
         amuf=arry(inow)
         dx=arry(inow+1)
         aj=arry(inow+2)
         amun=arry(inow+3)
         gnox=arry(inow+4)
         ggx=arry(inow+5)
         inow=inow+6
         ifst=inow
         intl=2
         call intrf(e,gfx,iest,ifst,ne,intl,arry)
         inow=inow+ne
      endif
   else
      aj=arry(inow)
      ! interpolation law of the evaluation (it was forced to 2;
      ! purr uses it) (DLA, IAEA, 10 Dec 2026)
      int=nint(arry(inow+1))
      ne=nint(arry(inow+2))
      amux=arry(inow+3)
      amun=arry(inow+4)
      amuf=arry(inow+6)
      inow=inow+7
      call intr(e,dx,gxx,gnox,ggx,gfx,inow,ne,int,arry)
      inow=inow+6*ne
   endif
   gj=(2*aj+1)/(4*spi+2)
   gnx=gnox*vl*e2*amun

   !--compute potential scattering and interference correction
   if (ispot.ne.1) then
      if (j.eq.1) spot=spot+abn*ab*(2*ll+1)*sin(ps)**2
      sint=sint-abn*ab*pi*gj*gnx*sin(ps)**2/dx

   !--compute etox statistical averages for this sequence
   else
      do is0=1,nsig0
         do itp=1,ntempu
            tk(ks,is0,itp)=0
            do kx=1,4
               t(kx,is0,itp)=0
            enddo
         enddo
      enddo
      d=dx
      ! overlap indicator and strength of this sequence
      ! (DLA, IAEA, 10 Dec 2026)
      rks(ks)=0
      do itp=1,ntempu
         rks(ks)=max(rks(ks),(gnx+ggx+gfx+gxx+del(itp))/d)
      enddo
      sks(ks)=gj*gnx/d
      ! Laplace method: keep the parameters of the sequence
      ! (DLA, IAEA, 10 Dec 2026)
      if (iurm.ge.1) then
         sqp(1,ks)=dx
         sqp(2,ks)=gj
         sqp(3,ks)=gnx
         sqp(4,ks)=ggx
         sqp(5,ks)=gfx
         if (gfx.le.small) sqp(5,ks)=0
         sqp(6,ks)=gxx
         if (gxx.lt.small) sqp(6,ks)=0
         ! competitive width with its degrees of freedom (none: no
         ! competition, as purr) (DLA, IAEA, 11 Dec 2026)
         sqp(12,ks)=nint(amux)
         sqp(7,ks)=nint(amun)
         sqp(8,ks)=nint(amuf)
         sqp(9,ks)=ps
         sqp(10,ks)=ab*abn
         sqp(11,ks)=del(1)
         go to 250
      endif
      mu=nint(amuf)
      if (gfx.le.small) mu=0
      nu=nint(amun)
      lu=nint(amux)
      if (gxx.lt.small) lu=0
      ! qp and qw are tabulated for 1 to 4 degrees of freedom, the
      ! ENDF-6 range (DLA, IAEA, 10 Dec 2026)
      if (mu.gt.4.or.nu.gt.4.or.lu.gt.4) call error('unresl',&
        'degrees of freedom above 4','(ENDF-6: 1 to 4)')
      gg(2)=ggx
      if (mu.eq.0) nqf=1
      if (mu.gt.0) nqf=nqp
      if (nu.eq.0) nqn=1
      if (nu.gt.0) nqn=nqp
      if (lu.eq.0) nqx=1
      if (lu.gt.0) nqx=nqp
      do kf=1,nqf
         if (mu.eq.0) gg(1)=gfx
         if (mu.gt.0) gg(1)=qp(kf,mu)*gfx
         do kn=1,nqn
            if (nu.eq.0) gg(3)=gnx
            if (nu.gt.0) gg(3)=qp(kn,nu)*gnx
            do kl=1,nqx
               if (lu.eq.0) gg(4)=gxx
               if (lu.gt.0) gg(4)=qp(kl,lu)*gxx
               gg(5)=gg(1)+gg(2)+gg(3)+gg(4)
               s0u=ab*gj*gg(3)/gg(5)
               do itp=1,ntempu
                  sti=gg(5)/del(itp)
                  do is0=1,nsig0
                     beta=sigm(is0)/s0u
                     if (beta.lt.zero.and.abs(beta).lt.one.and.noissue) then
                        call mess('unresl','Square root of negative number detected',&
                             &'Probably caused by negative background xs in urr')
                        noissue=.false.
                     endif
                     call ajku(beta,sti,xj,xk)
                     if (mu.gt.0) xj=xj*qw(kf,mu)
                     if (mu.gt.0) xk=xk*qw(kf,mu)
                     if (nu.gt.0) xj=xj*qw(kn,nu)
                     if (nu.gt.0) xk=xk*qw(kn,nu)
                     if (lu.gt.0) xj=xj*qw(kl,lu)
                     if (lu.gt.0) xk=xk*qw(kl,lu)
                     do kx=1,4
                        t(kx,is0,itp)=t(kx,is0,itp)+xj*gg(kx)
                     enddo
                     tk(ks,is0,itp)=tk(ks,is0,itp)+xk*gg(5)
                  enddo
               enddo
            enddo
         enddo
      enddo
      do itp=1,ntempu
         do is0=1,nsig0
            tk(ks,is0,itp)=ac*tk(ks,is0,itp)/d
            ttj=0
            do kx=1,4
               ttj=ttj+t(kx,is0,itp)
               kkx=kx+(ks-1)*3
               tl(kkx,is0,itp)=ac*t(kx,is0,itp)/d
            enddo
            tj(ks,is0,itp)=ac*ttj/d
         enddo
      enddo
   endif
  250 continue
  240 continue
  210 continue
   if (ispot.eq.0) go to 110

   !--Laplace method (DLA, IAEA, 10 Dec 2026)
   nsq=ks
   if (iurm.ge.1) then
      call ulapl(e,ks,sqp,sigbkg,spot,sig0,nsig0,sigu)
      ! probability table (DLA, IAEA, 12 Dec 2026)
      ! moments of the probability table stored: the tables follow
      ! once all the energies are done (DLA, IAEA, 13 Dec 2026)
      if (ltab.and.ieu.gt.0) then
         smom(:,:,ieu)=umom
         szi(:,ieu)=zint
         sfl(:,ieu)=ufl
         slfl(ieu)=lufl
         sbm(ieu)=ubmin
      endif
      go to 260
   endif

   !--compute average cross-sections by summing over sequences
   ns=ks
   do itp=1,ntempu
      do is0=1,nsig0
         yy(1)=0
         yy(2)=0
         yy(3)=0
         yj=0
         yk=0
         do ks=1,ns
            xk=0
            xj=0
            do ksp=1,ns
               if (ksp.ne.ks) then
                  xj=xj+tj(ksp,is0,itp)*abns(ksp)
                  xk=xk+tk(ksp,is0,itp)*abns(ksp)
               endif
            enddo
            do kx=1,3
               knm1=kx+(ks-1)*3
               yy(kx)=yy(kx)+tl(knm1,is0,itp)*(one-xj)*abns(ks)
            enddo
            ttt=tj(ks,is0,itp)*(one-xj)*abns(ks)
            yj=yj+ttt
            yk=yk+(tk(ks,is0,itp)&
              -tj(ks,is0,itp))*(one-xk)*abns(ks)+ttt
         enddo
         ! etox validity (DLA, IAEA, 9 Dec 2026)
         if (sigm(is0).le.zero) call uflag(nsgm,esgm,e)
         if (one-yj.le.tyjk.or.one-yk.le.tyjk) call uflag(nyjk,eyjk,e)
         sigf(itp,is0,4)=0
         do i=1,3
            sigf(itp,is0,i)=sigm(is0)*yy(i)/(one-yj)
            sigf(itp,is0,4)=sigf(itp,is0,4)+sigf(itp,is0,i)
         enddo
         fact=sig0(is0)
         term=(one-yj)/(one-yk)
         term1=fact*(yk-yj)/(1-yk)
         fact=sigbt
         sigtr=fact*term+term1
         sigf(itp,is0,5)=sigtr
      enddo
   enddo

   !--output cross section in desired order.
   do is=1,nsig0
      sigu(1,is)=sigf(1,is,4)+sigbt
      sigu(2,is)=sigf(1,is,3)+sigbkg(2)+spot+sint
      sigu(3,is)=sigf(1,is,1)+sigbkg(3)
      sigu(4,is)=sigf(1,is,2)+sigbkg(4)
      sigu(5,is)=sigf(1,is,5)
   enddo
  260 continue
   ! negative partials (e.g. a negative file 3 background, lssf=0,
   ! added to a shielded resonance part) raised to 1e-6 b, as purr
   ! does with each sample, the total with them; undefined values
   ! counted (message at the end) (DLA, IAEA, 9 and 13 Dec 2026)
   do is=1,nsig0
      lneg=.false.
      do ix=2,4
         if (sigu(ix,is).lt.zero) then
            lneg=.true.
            sigu(1,is)=sigu(1,is)+(sgmn6-sigu(ix,is))
            sigu(ix,is)=sgmn6
         endif
      enddo
      if (sigu(1,is).lt.zero) lneg=.true.
      if (any(sigu(1:5,is).ne.sigu(1:5,is))) lneg=.true.
      if (lneg) call uflag(nneg,eneg,e)
   enddo
   ! sigma0 of card 4 in [sigma_t,inf/50, 10 sigma_t,inf]: the dilute
   ! total at the largest sigma0 (DLA, IAEA, 14 Dec 2026)
   im=1
   do is=2,nsig0
      if (sig0(is).gt.sig0(im)) im=is
   enddo
   lneg=.true.
   do is=1,nsig0
      if (is.ne.im.and.sig0(is).ge.sigu(1,im)/50.and.&
        sig0(is).le.10*sigu(1,im)) lneg=.false.
   enddo
   if (lneg) call uflag(nsgr,esgr,e)
   ! overlapping resonances: largest indicator of the sequences with
   ! at least 5% of the largest strength (DLA, IAEA, 10 Dec 2026)
   ! (nsq: number of sequences; ks is one more after the etox loop)
   smx=maxval(sks(1:nsq))
   rovmx=0
   do i=1,nsq
      if (sks(i).ge.0.05e0_kr*smx) rovmx=max(rovmx,rks(i))
   enddo
   if (rovmx.gt.trov) call uflag(nrov,erov,e)
   rovg=max(rovg,rovmx)
   if (allocated(sigf)) then
      deallocate(sigf)
      deallocate(sigm)
      deallocate(abns)
      deallocate(tj)
      deallocate(tk)
      deallocate(tl)
      deallocate(t)
   endif
   return
   end subroutine unresl

   subroutine ulapl(e,ns,sqp,sigbkg,spot,sig0,nsig0,sigu)
   !-------------------------------------------------------------------
   ! Bondarenko cross sections by the Laplace method (iurm=1)
   ! (DLA, IAEA, 10 Dec 2026).
   !   <1/(sigt+s0)>      = int_0^inf exp(-s0 t) T(t) dt
   !   <sigx/(sigt+s0)>   = int_0^inf exp(-s0 t) Px(t) dt
   !   sigx(s0) = <sigx/(sigt+s0)>/<1/(sigt+s0)>
   ! with T(t)=<exp(-t sigt)> and Px(t)=<sigx exp(-t sigt)>.  The
   ! sequences are independent, so ln T and the Px are sums of the
   ! terms of each sequence (useqt).  The current-weighted total uses
   ! the same integrals with an extra factor t.  Where the integrand
   ! grows again (single-level totals below zero dominate the
   ! transform) the integral stops at its minimum (equivalent floor)
   ! and the point is counted (message at the end).
   ! With smin (floor of the total, as purr; DLA, IAEA, 11 Dec 2026)
   ! the averages are those of the floored total (ulflr): no cut.
   ! Output as unresl: total, elastic, fission, capture and
   ! current-weighted total for each sigma0.
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   integer::ns,nsig0
   real(kr)::e,sqp(12,*),sigbkg(4),spot,sig0(*),sigu(5,*)
   ! internals
   integer::i,is,kc
   logical::cut
   real(kr)::bel,bfi,bca,btot,sbar,smn,t1,tmax,s,h,h2,gmx
   real(kr)::f,f2,srmin,sm,fx(4),f2x(4)
   integer::ix,nsx
   real(kr)::tend,ya,yb,yc,den,u,w
   integer::j0
   real(kr)::tg(lnt),lt(lnt),pel(lnt),pfi(lnt),pca(lnt),pcx(lnt)
   real(kr)::g0(lnt),ptot(lnt)
   logical::lflr
   real(kr)::sref,bmin,r0,rate,gt,gt2,px(lnt,4),lts(lnt),pmu(4,lnt),pfl(6)
   real(kr)::ls(lnt),ael(lnt),afi(lnt),aca(lnt),acx(lnt)
   real(kr),parameter::zero=0
   real(kr),parameter::tsml=1.e-6_kr
   real(kr),parameter::tcut=1.e-6_kr

   !--backgrounds of each reaction (the elastic one includes the
   !--potential scattering; the resonance interference is in the
   !--single-level profiles)
   bel=spot+sigbkg(2)
   bfi=sigbkg(3)
   bca=sigbkg(4)
   btot=spot+sigbkg(1)

   !--logarithmic t grid, scaled with the mean total cross section
   sbar=btot
   do i=1,ns
      sbar=sbar+sqp(10,i)*sqp(2,i)*pi*sqp(3,i)/(2*sqp(1,i))&
        *cos(2*sqp(9,i))
   enddo
   sbar=max(sbar,tsml)
   smn=huge(smn)
   do is=1,nsig0
      if (sig0(is).ge.zero) smn=min(smn,sig0(is))
   enddo
   if (smn.eq.huge(smn)) smn=0
   ! tables fitted at the internal points (down to <sigt>/50): the t
   ! grid of the smallest sigma0 (DLA, IAEA, 14 Dec 2026)
   if (ltab.and.itab.eq.1) smn=0
   tmax=200/(smn+0.2e0_kr*max(spot,0.1e0_kr))
   ! geometric grid with lpo points per octave, from tmax down to
   ! tsml/sbar (at most lnt points): t(i+lpo) = 2 t(i), so that
   ! exp(-t(i+lpo) sigma) = exp(-t(i) sigma)**2 (useqt)
   t1=tsml/sbar
   ! at least lpo+2 points: with only large sigma0 (1e10) tmax can be
   ! below tsml/sbar; the integral is then in the first interval
   ! (DLA, IAEA, 11 Dec 2026)
   ntl=min(lnt,max(lpo+2,ceiling(lpo*log(tmax/t1)/log(2.e0_kr))+1))
   do i=1,ntl
      tg(i)=tmax*2.e0_kr**(-real(ntl-i,kr)/lpo)
   enddo

   !--ln T and partial moments: backgrounds plus the sequences
   do i=1,ntl
      lt(i)=btot*tg(i)
      pel(i)=bel
      pfi(i)=bfi
      pca(i)=bca
      pcx(i)=btot-bel-bfi-bca
   enddo
   srmin=0
   do is=1,ns
      call useqt(sqp(1,is),tg,ls,ael,afi,aca,acx,sm)
      do i=1,ntl
         lt(i)=lt(i)+ls(i)
         pel(i)=pel(i)+ael(i)
         pfi(i)=pfi(i)+afi(i)
         pca(i)=pca(i)+aca(i)
         pcx(i)=pcx(i)+acx(i)
      enddo
      srmin=min(srmin,sm)
   enddo
   do i=1,ntl
      ptot(i)=pel(i)+pfi(i)+pca(i)+pcx(i)
   enddo

   !--floor of the total (input smin, as purr): reference value
   !--min(sigma_t,inf, sigma_pot), sigma_t,inf the mean of the total
   !--(t=0) (DLA, IAEA, 11 Dec 2026)
   lflr=.false.
   if (smin.ne.zero) then
      sref=min(ptot(1),spot)
      if (smin.gt.zero) then
         bmin=smin*sref
      else
         bmin=-smin
         if (bmin.gt.fmaxr*sref) then
            bmin=fmaxr*sref
            call uflag(nsmr,esmr,e)
         endif
      endif
      ! the total is not below its non-elastic background (fission,
      ! capture and other reactions of file 3), as purr, which keeps
      ! the elastic of each sample >= 0 (LANL limit) before the floor:
      ! with an open competitive reaction (e.g. inelastic) above smin,
      ! the elastic of the lowest totals would be negative (DLA, IAEA,
      ! 12 Dec 2026)
      if (btot-bel.gt.bmin) then
         bmin=btot-bel
         call uflag(nflb,eflb,e)
      endif
      ! the elastic of each sample >= 1e-6 b, as purr (LANL rule)
      ! before the floor: the floor is raised to the total where the
      ! tilted mean of the elastic (its conditional mean given the
      ! total, saddle point) falls to elmin; below it the samples have
      ! a negative elastic and their total is their non-elastic
      ! (DLA, IAEA, 13 Dec 2026)
      do i=1,ntl-1
         if (ptot(i).le.bmin) exit
         if (pel(i).ge.elmin.and.pel(i+1).lt.elmin) then
            u=(pel(i)-elmin)/(pel(i)-pel(i+1))
            w=ptot(i)+u*(ptot(i+1)-ptot(i))
            if (w.gt.bmin) then
               bmin=w
               call uflag(nflz,eflz,e)
            endif
            exit
         endif
      enddo
      do i=1,ntl
         px(i,1)=pel(i)
         px(i,2)=pfi(i)
         px(i,3)=pca(i)
         px(i,4)=pcx(i)
      enddo
      call ulflr(bmin,tg,lt,px,ptot,lflr,lts,pmu,pfl)
      if (lflr) call uflag(nflr,eflr,e)
   endif
   ! floor for the check of the bands (DLA, IAEA, 12 Dec 2026)
   ubmin=0
   if (lflr) ubmin=bmin
   ! part below the floor: total max(bmin, <non-elastic>+elmin), the
   ! elastic the rest (>= elmin) (DLA, IAEA, 13 Dec 2026)
   lufl=.false.
   ufl=0
   if (lflr) then
      if (pfl(1).gt.zero) then
         lufl=.true.
         ufl(1)=pfl(1)
         ! partials >= 0 (their linear extrapolation below the floor
         ! can give small negative means, Na-22 ENDF/B-VIII.1)
         ufl(4)=max(pfl(3)/pfl(1),zero)
         ufl(5)=max(pfl(4)/pfl(1),zero)
         ufl(6)=max(pfl(5)/pfl(1),zero)
         ufl(2)=max(bmin,ufl(4)+ufl(5)+ufl(6)+elmin)
         ufl(3)=ufl(2)-ufl(4)-ufl(5)-ufl(6)
      endif
   endif

   !--single-level totals below zero present in the model at this
   !--energy: -ln T(t) has a maximum on the t grid (T grows again).
   !--Message only: they are left out (cut) only where they dominate
   !--the t integral of a sigma0 (DLA, IAEA, 10 Dec 2026)
   do i=2,ntl
      if (lt(i).lt.lt(i-1)-1.e-10_kr*abs(lt(i-1))) then
         call uflag(nnsl,ensl,e)
         exit
      endif
   enddo

   !--t integrals for each sigma0; with the probability tables
   !--(nbnd>=2) one more at sigma0=sdil for the dilute values and nzin
   !--internal points (14 Dec 2026), and the
   !--moments of each sigma0 are kept in umom (DLA, IAEA, 12 Dec 2026):
   !--  umom(1)=<1/(sigt+s0)>, umom(2)=<1/(sigt+s0)^2>,
   !--  umom(3:6)=<sigx/(sigt+s0)>, umom(7:10)=<sigx/(sigt+s0)^2>,
   !--  x = elastic, fission, capture, other (background, competition)
   do i=1,ntl
      px(i,1)=pel(i)
      px(i,2)=pfi(i)
      px(i,3)=pca(i)
      px(i,4)=pcx(i)
   enddo
   nsx=nsig0
   if (ltab) nsx=nsig0+1+nzin
   do is=1,nsx
      if (is.le.nsig0) then
         s=sig0(is)
      else if (is.eq.nsig0+1) then
         s=sdil
      else
         ! internal points of the tables, relative to the dilute total
         ! (just computed at sdil): <sigt> times 1/50, 1/15, 1/5, 1/2,
         ! 1, 2, 5, 10 and max(1e4, 20 <sigt>), and 0.1 b
         ! (DLA, IAEA, 14 Dec 2026)
         if (is.eq.nsig0+2) then
            w=(umom(3,nsig0+1)+umom(4,nsig0+1)+umom(5,nsig0+1)&
              +umom(6,nsig0+1))/umom(1,nsig0+1)
            zint(1)=w/50
            zint(2)=w/15
            zint(3)=w/5
            zint(4)=w/2
            zint(5)=w
            zint(6)=2*w
            zint(7)=5*w
            zint(8)=10*w
            zint(9)=max(1.e4_kr,20*w)
            ! and 0.1 b, used only below <sigt>/50 (DLA, IAEA, 14 Dec 2026)
            zint(10)=0.1e0_kr
         endif
         s=zint(is-nsig0-1)
      endif
      ! first interval [0,t1]: integrand at t=0 times exp(-s0 t)
      if (s*tg(1).gt.tsml) then
         h=(1-exp(-s*tg(1)))/s
         h2=(1-exp(-s*tg(1))*(1+s*tg(1)))/(s*s)
      else
         h=tg(1)
         h2=tg(1)**2/2
      endif
      if (lflr) then
         ! floor: the part of the total above bmin from the truncated
         ! transform Ts(t)=<exp(-t sigt), sigt>=bmin>, the conditional
         ! means of the partials pmu; the part below bmin at sigt=bmin
         ! (the elastic takes bmin-sigt); no cut, Ts(t) decays at least
         ! as exp(-bmin t) (DLA, IAEA, 11 Dec 2026)
         do i=1,ntl
            g0(i)=exp(min(lts(i)-s*tg(i),700.e0_kr))
         enddo
         ! first interval with the means at t1, tail beyond tmax as
         ! exp(-(bmin+s0) t) with the means at tmax
         r0=exp(lts(1))
         rate=bmin+s
         gt=g0(ntl)/rate
         gt2=g0(ntl)*(tg(ntl)/rate+1/rate**2)
         f=h*r0+gt
         f2=h2*r0+gt2
         do ix=1,4
            fx(ix)=h*r0*pmu(ix,1)+gt*pmu(ix,ntl)
            f2x(ix)=h2*r0*pmu(ix,1)+gt2*pmu(ix,ntl)
         enddo
         ! trapezoidal rule in ln t: integrands times t on the uniform
         ! ln t grid (DLA, IAEA, 12 Dec 2026: the rule in t had relative
         ! errors ~1e-3 on the geometric grid, which cancel in the
         ! Bondarenko ratios but not in the moments of the probability
         ! tables)
         do i=2,ntl
            h=log(tg(i)/tg(i-1))/2
            f=f+h*(tg(i)*g0(i)+tg(i-1)*g0(i-1))
            f2=f2+h*(tg(i)**2*g0(i)+tg(i-1)**2*g0(i-1))
            do ix=1,4
               fx(ix)=fx(ix)+h*(tg(i)*pmu(ix,i)*g0(i)&
                 +tg(i-1)*pmu(ix,i-1)*g0(i-1))
               f2x(ix)=f2x(ix)+h*(tg(i)**2*pmu(ix,i)*g0(i)&
                 +tg(i-1)**2*pmu(ix,i-1)*g0(i-1))
            enddo
         enddo
         ! part below bmin: probability pfl(1), means times it of the
         ! partials pfl(2:5) and of the total pfl(6); the elastic takes
         ! bmin-sigt
         ! (total ufl(2) >= bmin, elastic ufl(3) >= elmin; DLA, IAEA,
         ! 13 Dec 2026)
         w=1/(ufl(2)+s)
         f=f+pfl(1)*w
         f2=f2+pfl(1)*w*w
         fx(1)=fx(1)+pfl(1)*ufl(3)*w
         f2x(1)=f2x(1)+pfl(1)*ufl(3)*w*w
         do ix=2,4
            fx(ix)=fx(ix)+pfl(1+ix)*w
            f2x(ix)=f2x(ix)+pfl(1+ix)*w*w
         enddo
      else
         do i=1,ntl
            g0(i)=exp(min(-lt(i)-s*tg(i),700.e0_kr))
         enddo
         ! range: up to a negligible integrand, or up to its minimum if
         ! it grows again before
         gmx=g0(1)
         kc=ntl
         cut=.false.
         do i=2,ntl
            gmx=max(gmx,g0(i))
            if (g0(i).lt.1.e-12_kr*gmx) then
               kc=i
               exit
            endif
            if (g0(i).gt.g0(i-1).and.g0(i-1).lt.0.5e0_kr*gmx) then
               kc=i-1
               cut=.true.
               exit
            endif
         enddo
         f=h
         f2=h2
         do ix=1,4
            fx(ix)=h*px(1,ix)
            f2x(ix)=h2*px(1,ix)
         enddo
         ! end of the integration: tg(kc), or at a cut the minimum of
         ! ln(integrand) located by a parabola through the three points
         ! around it (uniform in ln t), so that the result does not
         ! depend on where the grid points fall
         j0=kc
         tend=tg(kc)
         if (cut.and.kc.ge.2.and.kc.lt.ntl) then
            ya=log(max(g0(kc-1),tiny(ya)))
            yb=log(max(g0(kc),tiny(yb)))
            yc=log(max(g0(kc+1),tiny(yc)))
            den=ya-2*yb+yc
            u=0
            if (den.gt.zero) u=min(max((ya-yc)/(2*den),-0.5e0_kr),0.5e0_kr)
            tend=tg(kc)*(tg(kc+1)/tg(kc))**u
            if (u.lt.zero) j0=kc-1
         endif
         ! trapezoidal rule in ln t up to tg(j0): integrands times t on
         ! the uniform ln t grid (DLA, IAEA, 12 Dec 2026, see above)
         do i=2,j0
            h=log(tg(i)/tg(i-1))/2
            f=f+h*(tg(i)*g0(i)+tg(i-1)*g0(i-1))
            f2=f2+h*(tg(i)**2*g0(i)+tg(i-1)**2*g0(i-1))
            do ix=1,4
               fx(ix)=fx(ix)+h*(tg(i)*px(i,ix)*g0(i)&
                 +tg(i-1)*px(i-1,ix)*g0(i-1))
               f2x(ix)=f2x(ix)+h*(tg(i)**2*px(i,ix)*g0(i)&
                 +tg(i-1)**2*px(i-1,ix)*g0(i-1))
            enddo
         enddo
         ! and from tg(j0) to tend, the integrands times t linear in
         ! ln t
         if (tend.gt.tg(j0).and.j0.lt.ntl) then
            i=j0+1
            w=log(tend/tg(j0))/log(tg(i)/tg(j0))
            h=log(tend/tg(j0))/2
            f=f+h*(2*tg(j0)*g0(j0)+w*(tg(i)*g0(i)-tg(j0)*g0(j0)))
            f2=f2+h*(2*tg(j0)**2*g0(j0)&
              +w*(tg(i)**2*g0(i)-tg(j0)**2*g0(j0)))
            do ix=1,4
               fx(ix)=fx(ix)+h*(2*tg(j0)*px(j0,ix)*g0(j0)&
                 +w*(tg(i)*px(i,ix)*g0(i)-tg(j0)*px(j0,ix)*g0(j0)))
               f2x(ix)=f2x(ix)+h*(2*tg(j0)**2*px(j0,ix)*g0(j0)&
                 +w*(tg(i)**2*px(i,ix)*g0(i)-tg(j0)**2*px(j0,ix)*g0(j0)))
            enddo
         endif
         ! counted when the integrand at the minimum is not negligible
         if (is.le.nsig0.and.cut.and.g0(kc).gt.tcut*gmx)&
           call uflag(ncut,ecut,e)
      endif
      ! total as the sum of the partials; current weighting with the
      ! second moments
      if (is.le.nsig0) then
         sigu(1,is)=(fx(1)+fx(2)+fx(3)+fx(4))/f
         sigu(2,is)=fx(1)/f
         sigu(3,is)=fx(2)/f
         sigu(4,is)=fx(3)/f
         sigu(5,is)=(f2x(1)+f2x(2)+f2x(3)+f2x(4))/f2
      endif
      if (ltab) then
         umom(1,is)=f
         umom(2,is)=f2
         do ix=1,4
            umom(2+ix,is)=fx(ix)
            umom(6+ix,is)=f2x(ix)
         enddo
      endif
   enddo
   return
   end subroutine ulapl

   subroutine urdheat(a,heat,eunr,nskip,ntemp,nunr,ihave)
   !-------------------------------------------------------------------
   ! Total (mt301) and partial heating of elastic (302), fission (318)
   ! and capture (402) of the pendf tape on the unresolved grid, for
   ! all temperatures, as purr (rdheat) (DLA, IAEA, 12 Dec 2026).
   ! ihave: 0 none, 1 mt301 only, 2 partials.
   !-------------------------------------------------------------------
   use util ! provides repoz
   use endf ! provides endf routines and variables
   ! externals
   integer::ntemp,nunr,ihave,nskip(ntemp)
   real(kr)::a(*),heat(4,nunr,ntemp),eunr(nunr)
   ! internals
   integer::nb,nw,itemp,idis,ix,ie
   real(kr)::e,enext,h

   call repoz(nin)
   call tpidio(nin,0,0,a,nb,nw)
   call findf(matd,1,451,nin)
   itemp=0
   ihave=0
   do while (itemp.lt.ntemp)
      itemp=itemp+1
      call skipmt(nskip(itemp),nin,a)
      call findf(matd,3,1,nin)
      mth=1
      do while (mth.ne.0)
         call contio(nin,0,0,a,nb,nw)
         if (mth.ne.0) then
            ix=0
            if (mth.eq.301) ix=1
            if (mth.eq.302) ix=2
            if (mth.eq.318) ix=3
            if (mth.eq.402) ix=4
            if (ix.gt.0) then
               e=0
               call gety1(e,enext,idis,h,nin,a)
               if (ix.eq.1.and.ihave.eq.0) ihave=1
               if (ix.gt.1) ihave=2
               do ie=1,nunr
                  e=abs(eunr(ie))
                  call gety1(e,enext,idis,h,nin,a)
                  heat(ix,ie,itemp)=h
               enddo
            endif
            call tosend(nin,0,0,a)
         endif
      enddo
      call tomend(nin,0,0,a)
   enddo
   call repoz(nin)
   return
   end subroutine urdheat

   subroutine wr153(t153,nbin,nunr,heat,ihave,temz,za,awr)
   !-------------------------------------------------------------------
   ! Write mt153 (probability tables) on the output pendf tape, in the
   ! format of purr (DLA, IAEA, 12 Dec 2026).  For each energy: the
   ! probability, total, elastic, fission, capture and heating of each
   ! band; with lssf=1 the cross sections are factors (ratios to the
   ! dilute values of the table, sum p_i sigx_i) and the heating a
   ! factor of mt301/sigma_t,inf.  Heating of band j as purr:
   !   h_j = [h_other + h_el sel_j/sel + h_fi sfi_j/sfi + h_ca sca_j/sca]
   !         / st_j,  h_other = h301-h302-h318-h402,
   ! which keeps sum p_j st_j h_j = h301 exactly; mt301 only: h301/st
   ! in all bands; never negative (1e-6 where mt301<=0, unshielded
   ! heating where a band is negative), as purr.
   !-------------------------------------------------------------------
   use util ! provides mess,sigfig
   use endf ! provides endf routines and variables
   ! externals
   integer::nbin,nunr,ihave
   real(kr)::t153(*),heat(4,nunr),temz,za,awr
   ! internals
   integer::ie,j,i,k0,nw,nb,lstart,nwds,nghz,nghfb
   real(kr)::sx(4),hh,hun
   logical::lhneg
   character(60)::strng1,strng2
   real(kr),dimension(:),allocatable::a
   real(kr),parameter::hmin6=1.e-6_kr
   real(kr),parameter::zero=0

   nw=12+(1+6*nbin)*nunr
   allocate(a(nw))
   a(1)=za
   a(2)=awr
   a(3)=iinel
   a(4)=iabso
   a(5)=intunr
   a(6)=nbin
   a(7)=temz
   a(8)=0
   a(9)=lssf
   a(10)=0
   a(11)=(1+6*nbin)*nunr
   a(12)=nunr
   nghz=0
   nghfb=0
   do ie=1,nunr
      k0=(ie-1)*(1+6*nbin)
      a(12+k0+1)=sigfig(t153(k0+1),7,0)
      ! dilute values of the table
      do i=1,4
         sx(i)=0
         do j=1,nbin
            sx(i)=sx(i)+t153(k0+1+j)*t153(k0+1+j+i*nbin)
         enddo
      enddo
      ! heating of each band, from the cross sections
      do j=1,nbin
         hh=0
         if (ihave.eq.1) then
            if (sx(1).ne.zero) hh=heat(1,ie)/sx(1)
         else if (ihave.eq.2) then
            hh=heat(1,ie)-heat(2,ie)-heat(3,ie)-heat(4,ie)
            ! partial kerma times the factor of the band (1 when the
            ! table has no such reaction, as purr)
            do i=2,4
               if (sx(i).ne.zero) then
                  hh=hh+heat(i,ie)*t153(k0+1+j+i*nbin)/sx(i)
               else
                  hh=hh+heat(i,ie)
               endif
            enddo
            if (t153(k0+1+j+nbin).ne.zero) hh=hh/t153(k0+1+j+nbin)
         endif
         t153(k0+1+j+5*nbin)=hh
      enddo
      ! never negative, as purr
      if (ihave.ge.1) then
         hun=0
         if (sx(1).ne.zero) hun=heat(1,ie)/sx(1)
         lhneg=.false.
         do j=1,nbin
            if (t153(k0+1+j+5*nbin).lt.zero) lhneg=.true.
         enddo
         if (heat(1,ie).le.zero) then
            if (heat(1,ie).lt.zero) nghz=nghz+1
            do j=1,nbin
               t153(k0+1+j+5*nbin)=hmin6
            enddo
         else if (lhneg) then
            nghfb=nghfb+1
            do j=1,nbin
               t153(k0+1+j+5*nbin)=hun
            enddo
         endif
      endif
      ! factors with lssf=1
      if (lssf.eq.1) then
         do i=1,4
            do j=1,nbin
               if (sx(i).ne.zero) then
                  t153(k0+1+j+i*nbin)=t153(k0+1+j+i*nbin)/sx(i)
               else
                  t153(k0+1+j+i*nbin)=1
               endif
            enddo
         enddo
         do j=1,nbin
            if (ihave.ge.1.and.heat(1,ie).gt.zero) then
               t153(k0+1+j+5*nbin)=t153(k0+1+j+5*nbin)*sx(1)/heat(1,ie)
            else if (ihave.eq.1) then
               t153(k0+1+j+5*nbin)=1
            endif
         enddo
      endif
      do j=2,1+6*nbin
         a(12+k0+j)=sigfig(t153(k0+j),7,0)
      enddo
   enddo
   if (nghz.gt.0) then
      write(strng1,'(i6,'' e with mt301<=0'')') nghz
      write(strng2,'(''ur heating set to 1e-6 there'')')
      call mess('unresr',strng1,strng2)
   endif
   if (nghfb.gt.0) then
      write(strng1,'(i6,'' e with negative heating bands'')') nghfb
      write(strng2,'(''partial kermas inconsistent: unshielded heating'')')
      call mess('unresr',strng1,strng2)
   endif

   !--write the section
   math=matd
   mfh=2
   mth=153
   call contio(0,nout,0,a,nb,nw)
   lstart=7
   nwds=(1+6*nbin)*nunr+6
   nw=nwds
   if (nw.gt.npage+6) nw=npage+6
   call listio(0,nout,0,a(lstart),nb,nw)
   do while (nb.ne.0)
      lstart=lstart+nw
      nwds=nwds-nw
      nw=nwds
      if (nw.gt.npage) nw=npage
      call moreio(0,nout,0,a(lstart),nb,nw)
   enddo
   call asend(nout,0)
   deallocate(a)
   return
   end subroutine wr153

   subroutine uptchk(temz)
   !-------------------------------------------------------------------
   ! Messages of the probability tables (nbnd>=2) for one temperature
   ! (DLA, IAEA, 12 Dec 2026).
   !-------------------------------------------------------------------
   use util ! provides mess
   ! externals
   real(kr)::temz
   ! internals
   character(60)::strng1,strng2

   if (nbred.gt.0) then
      write(strng1,'(i6,'' e with fewer bands possible, T='',1p,e9.2)')&
        nbred,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') ebred(1),ebred(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nbsp.gt.0) then
      write(strng1,'(i6,'' e with bands split to keep nbin, T='',&
        &1p,e9.2)') nbsp,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') ebsp(1),ebsp(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nbneg.gt.0) then
      write(strng1,'(i6,'' e with partials by nonneg. lsq, T='',&
        &1p,e9.2)') nbneg,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') ebneg(1),ebneg(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nbfl.gt.0) then
      write(strng1,'(i6,'' e with a floor band (as purr), T='',&
        &1p,e9.2)') nbfl,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') ebfl(1),ebfl(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nb2.gt.0) then
      write(strng1,'(i6,'' e with 2 bands, other conditions, T='',&
        &1p,e9.2)') nb2,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') eb2(1),eb2(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nbchk.gt.0) then
      write(strng1,'(i6,'' e with table off mt152 > 0.1%, T='',&
        &1p,e9.2)') nbchk,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' max'',0p,f7.3,&
        &''%'')') ebchk(1),ebchk(2),100*dbchk
      call mess('unresr',strng1,strng2)
   endif
   return
   end subroutine uptchk

   subroutine ulptab(e,nbin,sig0,nsig0,nus,bmin)
   !-------------------------------------------------------------------
   ! Probability table of nbin bands of the current energy (utab), from
   ! the moments umom of the Laplace method (DLA, IAEA, 12-13 Dec 2026).
   ! Where the floor holds more than 0.1% of the distribution, the
   ! tables with a band of its own for the floor (as purr) and without
   ! it are both built (ulpcore) and the one closest to the moments
   ! (total and capture, sigma0 in [<sigt>/50, max(1e4,10 <sigt>)]) is
   ! kept.  Fewer bands than nbin: the band of largest probability is
   ! split in two equal halves until nbin (message).  The bondarenko
   ! totals of the table are compared with those of the moments at all
   ! the sigma0 of the input (message above tptab).  sig0(1:nsig0): the
   ! nus sigma0 of card 4, sdil and the internal points (DLA, IAEA,
   ! 14 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::nbin,nsig0,nus
   real(kr)::e,sig0(*),bmin
   ! internals
   integer::nb,nb0,i,k,is,jmax
   logical::lfl(4),lfl0(4)
   real(kr)::tb(5,mxbnd),tb0(5,mxbnd),dtc,dtc0,dev,z,wsum,tsum,dd,pm
   real(kr),parameter::zero=0
   real(kr),parameter::ffl=1.e-3_kr

   call ulpcore(e,nbin,sig0,nsig0,nus,bmin,0,tb,nb,lfl,dtc)
   if (lufl) then
      if (ufl(1).gt.ffl) then
         call ulpcore(e,nbin,sig0,nsig0,nus,bmin,1,tb0,nb0,lfl0,dtc0)
         if (dtc0.lt.dtc) then
            tb=tb0
            nb=nb0
            lfl=lfl0
         endif
      endif
   endif
   if (lfl(1)) call uflag(nbred,ebred,e)
   if (lfl(2)) call uflag(nb2,eb2,e)
   if (lfl(3)) call uflag(nbneg,ebneg,e)
   if (lfl(4)) call uflag(nbfl,ebfl,e)

   !--bondarenko of the table against the moments at all sigma0
   if (nb.ge.2) then
      dev=0
      do is=1,nus
         z=sig0(is)
         wsum=0
         tsum=0
         do i=1,nb
            wsum=wsum+tb(1,i)/(tb(2,i)+z)
            tsum=tsum+tb(1,i)*tb(2,i)/(tb(2,i)+z)
         enddo
         dd=(umom(3,is)+umom(4,is)+umom(5,is)+umom(6,is))/umom(1,is)
         if (dd.gt.zero) dev=max(dev,abs(tsum/wsum/dd-1))
      enddo
      if (dev.gt.tptab) then
         call uflag(nbchk,ebchk,e)
         dbchk=max(dbchk,dev)
      endif
   endif

   !--fewer bands than nbin: split the band of largest probability
   if (nb.lt.nbin) call uflag(nbsp,ebsp,e)
   do while (nb.lt.nbin)
      jmax=1
      pm=tb(1,1)
      do i=2,nb
         if (tb(1,i).gt.pm) then
            pm=tb(1,i)
            jmax=i
         endif
      enddo
      tb(1,jmax)=tb(1,jmax)/2
      do i=nb,jmax,-1
         do k=1,5
            tb(k,i+1)=tb(k,i)
         enddo
      enddo
      nb=nb+1
   enddo
   do i=1,nbin
      do k=1,5
         utab(k,i)=tb(k,i)
      enddo
   enddo
   return
   end subroutine ulptab

   subroutine ulpcore(e,nbin,sig0,nsig0,nus,bmin,ifb,tb,nb,lfl,dtc)
   !-------------------------------------------------------------------
   ! Core of ulptab (DLA, IAEA, 13 Dec 2026): table of at most nbin
   ! bands, with (ifb=1, where the floor is above 0.1%) or without
   ! (ifb=0) a band of its own for the floor; output tb(1:5,1:nb) in
   ! increasing total, flags lfl (fewer bands, two bands from other
   ! conditions, partials by non-negative least squares, floor band)
   ! and dtc, the largest relative difference of the total and of the
   ! capture of the table from those of the moments for the sigma0 in
   ! [<sigt>/50, max(1e4,10 <sigt>)].
   ! sig0(1:nsig0): the nus sigma0 of card 4, sdil (dilute) at nus+1 and
   ! the internal points after it (itab=1; DLA, IAEA, 14 Dec 2026).
   ! Probability table of nbin bands (nbnd=2-6) from the moments of the
   ! Laplace method (umom), by rational Gauss quadrature (multipoint
   ! Pade approximation) of the Stieltjes function
   !   D(s0) = <1/(sigt+s0)>  (DLA, IAEA, 12 Dec 2026).
   ! A table (p_i, sigt_i) gives D_n(s0) = sum p_i/(sigt_i+s0); it is
   ! fixed by 2n conditions, satisfied exactly:
   !   - s0=infinity twice: sum p_i = 1 and the dilute total <sigt>;
   !   - 2n-2 conditions at the sigma0 of the input, in this order:
   !     the smallest sigma0, the one closest to <sigt>, the others in
   !     [<sigt>/50, 10 <sigt>] by the largest gap in ln s0, those below
   !     <sigt>/50 downwards, and then the derivatives
   !     dD/ds0=-<1/(sigt+s0)^2> at the same points.  Above 10 <sigt>,
   !     D differs from the dilute form only by the variance of sigt,
   !     at the level of the numerical precision: such points would
   !     give spurious bands (they are checked, not used).
   ! In x=c/(s0+c), c=<sigt>: 1/(sigt+s0)=x/(c+(sigt-c)x), D=x R(x),
   ! R=P/Q, deg P=n-1, P(0)=1/c, deg Q=n, Q(0)=1; the conditions are
   ! linear in the coefficients of P and Q.  The bands follow from the
   ! roots of Q and the residues of R.  The theory of the Stieltjes
   ! functions ensures real roots, p_i>0 and sigt_i within the support
   ! of the distribution (sigt_i>=bmin with the floor) for exact
   ! moments; otherwise (numerical noise) the table has one band less
   ! (message).  The partials of each band follow from <sigx> and n-1
   ! of the same conditions for <sigx/(sigt+s0)> (and the derivatives)
   ! (linear system); the elastic closes the total.  Fewer bands than
   ! nbin (not enough conditions, or bands rejected): the band of
   ! largest probability is split in two equal halves until nbin
   ! (message).  The bondarenko values of the table are compared with
   ! those of the moments at all the sigma0 of the input (message
   ! above tptab).
   ! Output: utab(1:5,1:nbin) = probability, total, elastic, fission,
   ! capture of each band, in increasing order of the total.
   !-------------------------------------------------------------------
   ! externals
   integer::nbin,nsig0,nus,ifb,nb
   real(kr)::e,sig0(*),bmin,tb(5,mxbnd),dtc
   logical::lfl(4)
   ! internals
   integer::nd,i,j,k,no,nc,ix,iz,iord(40),icd(2,80),jlow
   integer::is,iex,ic2(2,2),iv,nhi,nbb,iexb
   logical::ok,used(40),lred,l2,okb,lredb,l2b,lex(40)
   real(kr)::dx(4),stinf,c,z,gap,gmn,dd,tt,dev
   real(kr)::st(mxbnd),pr(mxbnd)
   real(kr)::wsum,tsum,tbb(5,mxbnd),devb,wc,cs
   real(kr),parameter::zero=0
   real(kr),parameter::zinf=1.e9_kr
   real(kr),parameter::sup=1.e4_kr,tsh=1.e-2_kr
   real(kr)::ft,q,w
   integer::nbt
   logical::lfb
   real(kr),dimension(:,:),allocatable::um0
   ! probability of the floor above which it has its own band, as purr
   real(kr),parameter::ffl=1.e-3_kr

   !--dilute values (moments at sdil)
   nd=nus+1
   do ix=1,4
      dx(ix)=umom(2+ix,nd)/umom(1,nd)
   enddo
   stinf=dx(1)+dx(2)+dx(3)+dx(4)
   c=stinf

   !--sigma0 points of the fit (DLA, IAEA, 14 Dec 2026): itab=0 those of
   !--card 4; itab=1 the internal points (relative to <sigt>) and those
   !--of card 4 in [<sigt>/50, max(1e4,10 <sigt>)], which have priority
   !--(an internal point within a factor 1.3 of one of them is not used)
   do i=1,nsig0
      lex(i)=.false.
      if (i.eq.nd.or.sig0(i).le.zero) lex(i)=.true.
      if (i.gt.nd.and.itab.eq.0) lex(i)=.true.
      if (i.lt.nd.and.itab.eq.1) then
         if (sig0(i).lt.stinf/50.or.sig0(i).gt.max(sup,10*stinf))&
           lex(i)=.true.
      endif
   enddo
   if (itab.eq.1) then
      do i=nd+1,nsig0
         do k=1,nus
            if (.not.lex(k)) then
               if (abs(log(sig0(i)/sig0(k))).lt.0.25e0_kr) lex(i)=.true.
            endif
         enddo
      enddo
      ! the internal point at 0.1 b (DLA, IAEA, 14 Dec 2026): an extra
      ! point below the range, used only when stinf/50 is more than a
      ! factor 1.3 above it; a sigma0 of card 4 within a factor 1.3 of
      ! it has priority and is used instead
      i=nd+nzin
      if (sig0(i).lt.stinf/65) then
         do k=1,nus
            if (sig0(k).gt.zero.and.&
              abs(log(sig0(i)/sig0(k))).lt.0.25e0_kr) then
               lex(k)=.false.
               lex(i)=.true.
            endif
         enddo
      else
         lex(i)=.true.
      endif
   endif

   !--floor band, as purr (first bin reserved for the floored samples
   !--when they are more than 0.1%): probability ufl(1), total ufl(2),
   !--partials ufl(3:6) (elastic >= 1e-6 b).  The other nbin-1 bands
   !--follow from the moments of the rest of the distribution (above
   !--the floor), normalized (DLA, IAEA, 13 Dec 2026)
   lfb=.false.
   nbt=nbin
   q=1
   if (ifb.eq.1.and.lufl.and.nbin.ge.2) then
      if (ufl(1).gt.ffl) lfb=.true.
   endif
   if (lfb) then
      nbt=nbin-1
      q=1-ufl(1)
      allocate(um0(10,nsig0))
      do iz=1,nsig0
         do k=1,10
            um0(k,iz)=umom(k,iz)
         enddo
         z=sig0(iz)
         w=1/(ufl(2)+z)
         umom(1,iz)=(umom(1,iz)-ufl(1)*w)/q
         umom(2,iz)=(umom(2,iz)-ufl(1)*w*w)/q
         do ix=1,4
            umom(2+ix,iz)=(umom(2+ix,iz)-ufl(1)*ufl(2+ix)*w)/q
            umom(6+ix,iz)=(umom(6+ix,iz)-ufl(1)*ufl(2+ix)*w*w)/q
         enddo
      enddo
      do ix=1,4
         dx(ix)=umom(2+ix,nd)/umom(1,nd)
      enddo
      stinf=dx(1)+dx(2)+dx(3)+dx(4)
      c=stinf
   endif

   !--two sets of conditions (DLA, IAEA, 13 Dec 2026): iv=1 sigma0 up
   !--to 10 stinf; iv=2 also those up to max(1e4,10 stinf) with a
   !--shielding 1-f_t >= tsh (above it, the moments are not precise
   !--enough).  The table closest to the moments in [stinf/50,
   !--max(1e4,10 stinf)] is kept.
   nbb=0
   devb=huge(devb)
   okb=.false.
   lredb=.false.
   l2b=.false.
   iexb=0
   do iv=1,2
   if (nbt.lt.2) exit
   nhi=0
      !--order of the sigma0 points
      no=0
      do i=1,nsig0
         used(i)=.false.
         if (sig0(i).ge.zinf.or.sig0(i).le.zero.or.lex(i)) used(i)=.true.
      enddo
      ! the sigma0 closest to <sigt>/50 (the smallest one when all are
      ! above): smaller sigma0 are not imposed (DLA, IAEA, 13 Dec 2026)
      j=0
      do i=1,nsig0
         if (.not.used(i)) then
            if (j.eq.0) then
               j=i
            else if (abs(log(50*sig0(i)/stinf)).lt.&
              abs(log(50*sig0(j)/stinf))) then
               j=i
            endif
         endif
      enddo
      if (j.gt.0) then
         no=no+1
         iord(no)=j
         used(j)=.true.
      endif
      ! closest to the dilute total
      j=0
      do i=1,nsig0
         if (.not.used(i)) then
            if (j.eq.0) then
               j=i
            else if (abs(log(sig0(i)/stinf)).lt.abs(log(sig0(j)/stinf))) then
               j=i
            endif
         endif
      enddo
      if (j.gt.0) then
         if (no.eq.0) then
            no=no+1
            iord(no)=j
            used(j)=.true.
         else if (abs(log(sig0(j)/stinf)).lt.abs(log(sig0(iord(1))/stinf)))&
           then
            no=no+1
            iord(no)=j
            used(j)=.true.
         endif
      endif
      ! itab=1: the point near 0.1 b below stinf/50, fourth, after the
      ! first point of the range, and only with 5 bands or more from
      ! the quadrature (without the floor band): with 4 bands (6
      ! conditions of the total, 3 of the partials) it takes the place
      ! of a point of the range and the capture of the range gets
      ! worse (DLA, IAEA, 15 Dec 2026)
      jlow=0
      if (itab.eq.1.and.nbt.ge.5) then
         j=0
         do i=1,nsig0
            if (.not.used(i).and.sig0(i).lt.stinf/50) then
               if (j.eq.0) then
                  j=i
               else if (sig0(i).gt.sig0(j)) then
                  j=i
               endif
            endif
         enddo
         if (j.gt.0) then
            jlow=j
            used(j)=.true.
         endif
      endif
      ! the others in [stinf/50,10 stinf], by the largest gap in ln s0
      do
         j=0
         gap=-1
         do i=1,nsig0
            ! above 10 stinf (up to max(1e4,10 stinf)) only with shielding
            ! 1-f_t >= tsh (otherwise below the precision of the moments)
            ft=(umom(3,i)+umom(4,i)+umom(5,i)+umom(6,i))/umom(1,i)/stinf
            if (.not.used(i).and.sig0(i).ge.stinf/50.and.&
              (sig0(i).le.10*stinf.or.(iv.eq.2.and.&
              sig0(i).le.max(sup,10*stinf).and.1-ft.ge.tsh))) then
               gmn=huge(gmn)
               do k=1,no
                  gmn=min(gmn,abs(log(sig0(i)/sig0(iord(k)))))
               enddo
               if (gmn.gt.gap) then
                  gap=gmn
                  j=i
               endif
            endif
         enddo
         if (j.eq.0) exit
         no=no+1
         iord(no)=j
         used(j)=.true.
         if (sig0(j).gt.10*stinf) nhi=nhi+1
         if (jlow.gt.0) then
            no=no+1
            iord(no)=jlow
            jlow=0
         endif
      enddo
      if (jlow.gt.0) then
         no=no+1
         iord(no)=jlow
         jlow=0
      endif
      ! those below stinf/50, downwards
      do
         j=0
         do i=1,nsig0
            if (.not.used(i).and.sig0(i).lt.stinf/50) then
               if (j.eq.0) then
                  j=i
               else if (sig0(i).gt.sig0(j)) then
                  j=i
               endif
            endif
         enddo
         if (j.eq.0) exit
         no=no+1
         iord(no)=j
         used(j)=.true.
      enddo
      ! conditions: values, then derivatives
      nc=0
      do k=1,no
         nc=nc+1
         icd(1,nc)=iord(k)
         icd(2,nc)=0
      enddo
      do k=1,no
         nc=nc+1
         icd(1,nc)=iord(k)
         icd(2,nc)=1
      enddo

      !--number of bands: as requested, or as the conditions allow
      nb=nbt
      if (2*nb-2.gt.nc) nb=nc/2+1
      lred=nb.lt.nbt

      !--table of the total (rational interpolation); one band less while
      !--not valid.  The partials never reduce the bands: when the exact
      !--solution gives negative partials, they follow from non-negative
      !--least squares on all the conditions (DLA, IAEA, 13 Dec 2026)
      ok=.false.
      l2=.false.
      iex=0
      do while (nb.ge.2)
         call ultot(nb,icd,sig0,c,bmin,pr,st,ok)
         if (ok) exit
         nb=nb-1
         lred=.true.
      enddo
      ! with finite sigma0 in the input, never less than two bands: other
      ! pairs of conditions (values and derivatives) for two bands
      if (.not.ok.and.nc.ge.1.and.nbt.ge.2) then
         nb=2
         do k=1,nc
            do i=1,nc
               if (i.ne.k) then
                  ic2(1,1)=icd(1,k)
                  ic2(2,1)=icd(2,k)
                  ic2(1,2)=icd(1,i)
                  ic2(2,2)=icd(2,i)
                  call ultot(nb,ic2,sig0,c,bmin,pr,st,ok)
                  if (ok) exit
               endif
            enddo
            if (ok) exit
         enddo
         l2=ok
      endif
      if (.not.ok) nb=1
      if (ok) then
         call ulpart(nb,pr,st,no,iord,icd,sig0,dx,tb,iex)
      endif
   if (iv.eq.2.and.nhi.eq.0) exit
   ! deviation of the total of the table in [stinf/50,max(1e4,10 stinf)]
   if (ok) then
      dev=0
      do is=1,nsig0
         if (lex(is)) cycle
         z=sig0(is)
         if (z.lt.stinf/50.or.z.gt.max(sup,10*stinf)) cycle
         wsum=0
         tsum=0
         do i=1,nb
            wsum=wsum+tb(1,i)/(tb(2,i)+z)
            tsum=tsum+tb(1,i)*tb(2,i)/(tb(2,i)+z)
         enddo
         dd=(umom(3,is)+umom(4,is)+umom(5,is)+umom(6,is))/umom(1,is)
         if (dd.gt.zero) dev=max(dev,abs(tsum/wsum/dd-1))
      enddo
   else
      dev=huge(dev)/2
   endif
   if (nbb.eq.0.or.dev.lt.devb) then
      devb=dev
      nbb=nb
      okb=ok
      lredb=lred.and.ok
      l2b=l2
      iexb=iex
      tbb=tb
   endif
   enddo
   nb=nbb
   ok=okb
   if (nbb.gt.0) tb=tbb
   lfl(1)=lredb
   lfl(2)=l2b
   lfl(3)=ok.and.iexb.eq.1
   lfl(4)=.false.
   if (.not.ok) nb=1

   !--no valid table: one band with the dilute values
   if (nb.lt.2) then
      nb=1
      tb(1,1)=1
      tb(2,1)=stinf
      tb(3,1)=dx(1)
      tb(4,1)=dx(2)
      tb(5,1)=dx(3)
   endif

   !--floor band first, the others with their probability times
   !--1-p_floor; moments and dilute values of the whole distribution
   !--back (DLA, IAEA, 13 Dec 2026)
   if (lfb) then
      do i=nb,1,-1
         do k=1,5
            tb(k,i+1)=tb(k,i)
         enddo
         tb(1,i+1)=q*tb(1,i+1)
      enddo
      do k=1,5
         tb(k,1)=ufl(k)
      enddo
      nb=nb+1
      do iz=1,nsig0
         do k=1,10
            umom(k,iz)=um0(k,iz)
         enddo
      enddo
      deallocate(um0)
      do ix=1,4
         dx(ix)=umom(2+ix,nd)/umom(1,nd)
      enddo
      stinf=dx(1)+dx(2)+dx(3)+dx(4)
      lfl(4)=.true.
   endif

   if (nb.ge.2) then
      ! increasing total
      do i=2,nb
         do j=i,2,-1
            if (tb(2,j).lt.tb(2,j-1)) then
               do k=1,5
                  tt=tb(k,j)
                  tb(k,j)=tb(k,j-1)
                  tb(k,j-1)=tt
               enddo
            endif
         enddo
      enddo
   endif

   !--total and capture of the table against those of the moments in
   !--[stinf/50, max(1e4,10 stinf)]
   dtc=0
   do is=1,nsig0
      if (lex(is)) cycle
      z=sig0(is)
      if (z.lt.stinf/50.or.z.gt.max(sup,10*stinf)) cycle
      wsum=0
      tsum=0
      cs=0
      do i=1,nb
         wc=tb(1,i)/(tb(2,i)+z)
         wsum=wsum+wc
         tsum=tsum+wc*tb(2,i)
         cs=cs+wc*tb(5,i)
      enddo
      dd=(umom(3,is)+umom(4,is)+umom(5,is)+umom(6,is))/umom(1,is)
      if (dd.gt.zero) dtc=max(dtc,abs(tsum/wsum/dd-1))
      dd=umom(5,is)/umom(1,is)
      if (dd.gt.zero) dtc=max(dtc,abs(cs/wsum/dd-1))
   enddo
   return
   end subroutine ulpcore

   subroutine ultot(nb,icd,sig0,c,bmin,pr,st,ok)
   !-------------------------------------------------------------------
   ! Table of the total of nb bands (probabilities pr, totals st) by
   ! rational interpolation of D(s0)=<1/(sigt+s0)> at s0=infinity
   ! (twice) and at the 2nb-2 conditions icd (sigma0 index, 0 value or
   ! 1 derivative), from the moments umom (DLA, IAEA, 13 Dec 2026).
   ! ok=.false. for complex roots, p<=0 or totals below the floor bmin.
   !-------------------------------------------------------------------
   ! externals
   integer::nb,icd(2,*)
   real(kr)::sig0(*),c,bmin,pr(*),st(*)
   logical::ok
   ! internals
   integer::na,nu,i,j,k,iz,id
   real(kr)::am(2*mxbnd-1,2*mxbnd),sol(2*mxbnd-1),pc(mxbnd),qc(mxbnd+1),z,x,dv,d2,r,rp
   complex(kr)::rt(mxbnd),pv,dq
   real(kr),parameter::zero=0

   na=nb-1
   nu=na+nb
   do i=1,nu
      do j=1,nu+1
         am(i,j)=0
      enddo
   enddo
   ! s0=infinity: <sigt>=c, a1-q1/c=0
   am(1,1)=1
   am(1,na+1)=-1/c
   do k=1,2*nb-2
      iz=icd(1,k)
      id=icd(2,k)
      z=sig0(iz)
      x=c/(z+c)
      dv=umom(1,iz)
      d2=umom(2,iz)
      r=dv/x
      if (id.eq.0) then
         ! P(x)-R Q(x)=0
         do j=1,na
            am(k+1,j)=x**j
         enddo
         do j=1,nb
            am(k+1,na+j)=-r*x**j
         enddo
         am(k+1,nu+1)=r-1/c
      else
         ! P'(x)-R'Q(x)-R Q'(x)=0, R'=(D2 c/x-D)/x^2
         rp=(d2*c/x-dv)/x**2
         do j=1,na
            am(k+1,j)=j*x**(j-1)
         enddo
         do j=1,nb
            am(k+1,na+j)=-rp*x**j-r*j*x**(j-1)
         enddo
         am(k+1,nu+1)=rp
      endif
   enddo
   call ulsolv(am,2*mxbnd-1,nu,sol,ok)
   if (ok) then
      pc(1)=1/c
      do j=1,na
         pc(j+1)=sol(j)
      enddo
      qc(1)=1
      do j=1,nb
         qc(j+1)=sol(na+j)
      enddo
      ! roots of Q, bands: sigt_i=c(1-1/x_i), p_i=c a_i P(x_i)/Q'(x_i)
      call ulroot(qc,nb,rt,ok)
   endif
   if (ok) then
      do i=1,nb
         if (abs(aimag(rt(i))).gt.1.e-8_kr*abs(rt(i))) ok=.false.
      enddo
   endif
   if (ok) then
      do i=1,nb
         x=real(rt(i),kr)
         pv=0
         do j=na+1,1,-1
            pv=pv*x+pc(j)
         enddo
         dq=0
         do j=nb+1,2,-1
            dq=dq*x+(j-1)*qc(j)
         enddo
         st(i)=c*(1-1/x)
         pr(i)=real(c*(-1/x)*pv/dq,kr)
         if (pr(i).le.zero) ok=.false.
         if (st(i).lt.0.999e0_kr*bmin.or.st(i).le.zero) ok=.false.
      enddo
   endif
   return
   end subroutine ultot

   subroutine ulpart(nb,pr,st,no,iord,icd,sig0,dx,tb,iex)
   !-------------------------------------------------------------------
   ! Partials of the nb bands (pr, st) of the table (DLA, IAEA, 13 Dec
   ! 2026).  Fission and capture: exact solution of <sigx> and the
   ! first nb-1 conditions icd for <sigx/(sigt+s0)> (and derivatives);
   ! the other reactions (file 3 background) are the same in all the
   ! bands; the elastic closes the total.  When a partial is negative,
   ! fission and capture follow from non-negative least squares on
   ! <sigx> (weighted 1000) and the values and derivatives at all the
   ! sigma0 points iord (relative residuals), and where the elastic
   ! would be negative, fission and capture are scaled to close the
   ! total (iex=1).  Tiny negatives (rounding) are set to zero.
   ! Output: tb(1:5,1:nb) = probability, total, elastic, fission,
   ! capture.
   !-------------------------------------------------------------------
   ! externals
   integer::nb,no,iord(*),icd(2,*),iex
   real(kr)::pr(*),st(*),sig0(*),dx(4),tb(5,mxbnd)
   ! internals
   integer::i,k,ix,iz,id,m
   logical::lok
   real(kr)::bm(mxbnd,mxbnd+1),sol(mxbnd),z,rhs,w,sx,f
   real(kr)::ga(61,mxbnd),gb(61)
   real(kr),parameter::zero=0
   real(kr),parameter::tol=1.e-6_kr

   iex=0
   do i=1,nb
      tb(1,i)=pr(i)
      tb(2,i)=st(i)
      tb(3,i)=dx(4)
   enddo
   !--exact solution
   lok=.true.
   do ix=2,3
      do i=1,nb
         bm(1,i)=pr(i)
      enddo
      bm(1,nb+1)=dx(ix)
      do k=1,nb-1
         iz=icd(1,k)
         id=icd(2,k)
         z=sig0(iz)
         do i=1,nb
            if (id.eq.0) then
               bm(k+1,i)=pr(i)/(st(i)+z)
            else
               bm(k+1,i)=pr(i)/(st(i)+z)**2
            endif
         enddo
         if (id.eq.0) then
            bm(k+1,nb+1)=umom(2+ix,iz)
         else
            bm(k+1,nb+1)=umom(6+ix,iz)
         endif
      enddo
      call ulsolv(bm,mxbnd,nb,sol,lok)
      if (.not.lok) exit
      do i=1,nb
         tb(2+ix,i)=sol(i)
      enddo
   enddo
   if (lok) then
      do i=1,nb
         if (tb(4,i).lt.-tol*st(i).or.tb(5,i).lt.-tol*st(i).or.&
           st(i)-tb(3,i)-tb(4,i)-tb(5,i).lt.-tol*st(i)) lok=.false.
      enddo
   endif
   !--non-negative least squares
   if (.not.lok) then
      iex=1
      do ix=2,3
         if (dx(ix).le.zero) then
            do i=1,nb
               tb(2+ix,i)=0
            enddo
            cycle
         endif
         m=1
         w=1000/dx(ix)
         do i=1,nb
            ga(1,i)=w*pr(i)
         enddo
         gb(1)=w*dx(ix)
         do id=0,1
            do k=1,no
               iz=iord(k)
               z=sig0(iz)
               if (id.eq.0) then
                  rhs=umom(2+ix,iz)
               else
                  rhs=umom(6+ix,iz)
               endif
               if (rhs.le.zero) cycle
               m=m+1
               w=1/rhs
               do i=1,nb
                  if (id.eq.0) then
                     ga(m,i)=w*pr(i)/(st(i)+z)
                  else
                     ga(m,i)=w*pr(i)/(st(i)+z)**2
                  endif
               enddo
               gb(m)=1
            enddo
         enddo
         call ulnnls(ga,61,m,nb,gb,sol)
         do i=1,nb
            tb(2+ix,i)=sol(i)
         enddo
      enddo
   endif
   !--no negative partials; the elastic closes the total
   do i=1,nb
      tb(4,i)=max(tb(4,i),zero)
      tb(5,i)=max(tb(5,i),zero)
      sx=st(i)-tb(3,i)
      if (sx.lt.zero) then
         tb(3,i)=st(i)
         sx=0
      endif
      if (tb(4,i)+tb(5,i).gt.sx) then
         f=sx/(tb(4,i)+tb(5,i))
         tb(4,i)=f*tb(4,i)
         tb(5,i)=f*tb(5,i)
      endif
      tb(3,i)=st(i)-tb(3,i)-tb(4,i)-tb(5,i)
      tb(3,i)=max(tb(3,i),zero)
   enddo
   return
   end subroutine ulpart

   subroutine ulnnls(a,lda,m,n,b,x)
   !-------------------------------------------------------------------
   ! Non-negative least squares min |a x - b|, x>=0, for small n (<=6)
   ! by enumeration of the free sets: the least-squares solution of each
   ! subset of columns (normal equations); the best non-negative one
   ! is the solution (DLA, IAEA, 13 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::lda,m,n
   real(kr)::a(lda,*),b(*),x(*)
   ! internals
   integer::mask,i,j,k,nf,jf(mxbnd)
   logical::ok,good
   real(kr)::g(mxbnd,mxbnd+1),y(mxbnd),r,rbest,t

   rbest=0
   do k=1,m
      rbest=rbest+b(k)**2
   enddo
   do i=1,n
      x(i)=0
   enddo
   do mask=1,2**n-1
      nf=0
      do i=1,n
         if (btest(mask,i-1)) then
            nf=nf+1
            jf(nf)=i
         endif
      enddo
      do i=1,nf
         do j=1,nf
            t=0
            do k=1,m
               t=t+a(k,jf(i))*a(k,jf(j))
            enddo
            g(i,j)=t
         enddo
         t=0
         do k=1,m
            t=t+a(k,jf(i))*b(k)
         enddo
         g(i,nf+1)=t
      enddo
      call ulsolv(g,mxbnd,nf,y,ok)
      if (.not.ok) cycle
      good=.true.
      do i=1,nf
         if (y(i).lt.0) good=.false.
      enddo
      if (.not.good) cycle
      r=0
      do k=1,m
         t=-b(k)
         do i=1,nf
            t=t+a(k,jf(i))*y(i)
         enddo
         r=r+t**2
      enddo
      if (r.lt.rbest) then
         rbest=r
         do i=1,n
            x(i)=0
         enddo
         do i=1,nf
            x(jf(i))=y(i)
         enddo
      endif
   enddo
   return
   end subroutine ulnnls

   subroutine ulsolv(a,lda,n,x,ok)
   !-------------------------------------------------------------------
   ! Solve the linear system a(1:n,1:n) x = a(1:n,n+1) by gaussian
   ! elimination with partial pivoting (DLA, IAEA, 12 Dec 2026).
   ! ok=.false. for a singular matrix.
   !-------------------------------------------------------------------
   ! externals
   integer::lda,n
   real(kr)::a(lda,*),x(*)
   logical::ok
   ! internals
   integer::i,j,k,ip
   real(kr)::amax,f,tt,scl

   ok=.true.
   scl=0
   do i=1,n
      do j=1,n
         scl=max(scl,abs(a(i,j)))
      enddo
   enddo
   if (scl.eq.0) then
      ok=.false.
      return
   endif
   do k=1,n
      ip=k
      amax=abs(a(k,k))
      do i=k+1,n
         if (abs(a(i,k)).gt.amax) then
            amax=abs(a(i,k))
            ip=i
         endif
      enddo
      if (amax.le.1.e-14_kr*scl) then
         ok=.false.
         return
      endif
      if (ip.ne.k) then
         do j=k,n+1
            tt=a(k,j)
            a(k,j)=a(ip,j)
            a(ip,j)=tt
         enddo
      endif
      do i=k+1,n
         f=a(i,k)/a(k,k)
         do j=k,n+1
            a(i,j)=a(i,j)-f*a(k,j)
         enddo
      enddo
   enddo
   do i=n,1,-1
      tt=a(i,n+1)
      do j=i+1,n
         tt=tt-a(i,j)*x(j)
      enddo
      x(i)=tt/a(i,i)
   enddo
   return
   end subroutine ulsolv

   subroutine ulroot(q,n,rt,ok)
   !-------------------------------------------------------------------
   ! Roots of the polynomial q(1)+q(2) x+...+q(n+1) x**n (n<=6) by
   ! Laguerre's method with deflation, each root polished on the full
   ! polynomial (DLA, IAEA, 12 Dec 2026).  ok=.false. if the leading
   ! coefficient vanishes or the iteration does not converge.
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::q(*)
   complex(kr)::rt(*)
   logical::ok
   ! internals
   integer::j,m
   complex(kr)::a(mxbnd+1),ad(mxbnd+1),xr,b,c
   logical::conv

   ok=.true.
   if (abs(q(n+1)).le.1.e-14_kr*maxval(abs(q(1:n+1)))) then
      ok=.false.
      return
   endif
   do j=1,n+1
      a(j)=q(j)
      ad(j)=q(j)
   enddo
   do m=n,1,-1
      xr=0
      call ulagr(ad,m,xr,conv)
      if (.not.conv) then
         ok=.false.
         return
      endif
      ! polish on the full polynomial
      call ulagr(a,n,xr,conv)
      rt(m)=xr
      ! deflation by (x-xr): quotient in ad(1:m)
      b=ad(m+1)
      do j=m,1,-1
         c=ad(j)
         ad(j)=b
         b=c+b*xr
      enddo
   enddo
   return
   end subroutine ulroot

   subroutine ulagr(a,m,x,conv)
   !-------------------------------------------------------------------
   ! One root of the polynomial a(1)+a(2) x+...+a(m+1) x**m by
   ! Laguerre's method, from the initial value x (DLA, IAEA,
   ! 12 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::m
   complex(kr)::a(*),x
   logical::conv
   ! internals
   integer::it,j
   complex(kr)::b,d,f,g,g2,h,sq,gp,gm,dx
   real(kr)::err,abx
   integer,parameter::maxit=200

   conv=.false.
   do it=1,maxit
      b=a(m+1)
      err=abs(b)
      d=0
      f=0
      abx=abs(x)
      do j=m,1,-1
         f=x*f+d
         d=x*d+b
         b=x*b+a(j)
         err=abs(b)+abx*err
      enddo
      err=err*epsilon(abx)
      if (abs(b).le.err) then
         conv=.true.
         return
      endif
      g=d/b
      g2=g*g
      h=g2-2*f/b
      sq=sqrt((m-1)*(m*h-g2))
      gp=g+sq
      gm=g-sq
      if (abs(gp).lt.abs(gm)) gp=gm
      if (abs(gp).gt.0) then
         dx=m/gp
      else
         dx=(1+abx)*cmplx(cos(real(it,kr)),sin(real(it,kr)),kind=kr)
      endif
      x=x-dx
      if (abs(dx).le.epsilon(abx)*abs(x)) then
         conv=.true.
         return
      endif
   enddo
   return
   end subroutine ulagr

   subroutine ulflr(bmin,tg,lt,px,ptot,lflr,lts,pmu,pfl)
   !-------------------------------------------------------------------
   ! Floor bmin (barns) of the total cross section in the Laplace
   ! method, as purr with smin (DLA, IAEA, 11 Dec 2026).
   ! The energies with sigt<bmin are those whose saddle point is
   ! beyond ts, m(ts)=bmin, m(t)=-d ln T/dt the tilted mean of the
   ! total.  Beyond ts the transform is dominated by the single-level
   ! totals below zero and is not used: the distribution tilted at ts
   ! is taken as a gaussian N(bmin,V), V=-dm/dt at ts.  With a=ts-t,
   !   L(t)  = <exp(-t sigt), sigt<bmin>
   !         = T(ts) exp(a bmin+a^2 V/2) Phi(-a sqrt(V))
   !   Ts(t) = <exp(-t sigt), sigt>=bmin>
   !         = T(t)-L(t) for t<ts (T exact there)
   !         = T(ts) exp(a bmin+a^2 V/2) Phi(a sqrt(V)) for t>=ts.
   ! The partials are linear in sigt around bmin (slopes dpx/dm at ts),
   ! so that their conditional means follow from the mean shift of the
   ! truncated gaussian.  Checked against a ladder Monte Carlo with
   ! the same floor (Nd-143, Nd-144, Sm-150, La-139, U-238, Fe-58):
   ! factors within 1-3% where the cut was off by 10-60%.
   ! Output: lflr (the floor acts at this energy: m(t)<bmin on the t
   ! grid), log Ts on the t grid (lts), conditional means of the
   ! partials above bmin (pmu), and below bmin the probability (pfl(1)),
   ! the means times it of the partials (pfl(2:5)) and of the total
   ! (pfl(6)).
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   logical::lflr
   real(kr)::bmin,tg(*),lt(*),px(lnt,4),ptot(*),lts(*),pmu(4,*),pfl(6)
   ! internals
   integer::i,i1,j,x
   real(kr)::dl,u,ts,lts0,v0,v1,vs,sv,dm0,dm1,dms,a,z,lg,r,d,pn
   real(kr)::pxs(4),cx(4)
   real(kr),parameter::vsml=1.e-300_kr

   !--first point of the t grid with m(t)<bmin
   lflr=.false.
   i1=0
   do i=1,ntl
      if (ptot(i).lt.bmin) then
         i1=i
         exit
      endif
   enddo
   if (i1.le.1) return
   lflr=.true.

   !--saddle point ts, linear in ln t; values there
   ! uniform step in ln t of the geometric grid
   dl=log(2.e0_kr)/lpo
   u=(ptot(i1-1)-bmin)/(ptot(i1-1)-ptot(i1))
   ts=tg(i1-1)*(tg(i1)/tg(i1-1))**u
   lts0=-(lt(i1-1)+u*(lt(i1)-lt(i1-1)))
   ! dm/d ln t at the two points, V=-dm/dt (log interpolation)
   dm0=uderl(ptot,i1-1,dl)
   dm1=uderl(ptot,i1,dl)
   v0=max(-dm0/tg(i1-1),vsml)
   v1=max(-dm1/tg(i1),vsml)
   vs=exp(log(v0)+u*(log(v1)-log(v0)))
   sv=sqrt(vs)
   dms=dm0+u*(dm1-dm0)
   ! partials at ts and their slopes dpx/dm
   do x=1,4
      pxs(x)=px(i1-1,x)+u*(px(i1,x)-px(i1-1,x))
      cx(x)=0
      if (dms.ne.0) cx(x)=(uderl(px(1,x),i1-1,dl)&
        +u*(uderl(px(1,x),i1,dl)-uderl(px(1,x),i1-1,dl)))/dms
   enddo

   !--truncated transform and conditional means on the t grid
   do j=1,ntl
      a=ts-tg(j)
      z=a*sv
      lg=lts0+a*bmin+a*a*vs/2
      if (tg(j).lt.ts) then
         ! below ts: Ts=T-L; mean shift of sigt below bmin
         r=exp(min(lg+ulogn(-z)+lt(j),0.e0_kr))
         d=a*vs-sv*exp(ulogp(-z)-ulogn(-z))
         lts(j)=-lt(j)+log(max(1-r,vsml))
         do x=1,4
            pmu(x,j)=(px(j,x)-r*(pxs(x)+cx(x)*d))/max(1-r,1.e-10_kr)
         enddo
      else
         ! above ts: gaussian form; mean shift of sigt above bmin
         lts(j)=lg+ulogn(z)
         d=a*vs+sv*exp(ulogp(z)-ulogn(z))
         do x=1,4
            pmu(x,j)=pxs(x)+cx(x)*d
         enddo
      endif
   enddo

   !--below bmin (t=0): probability and means times it
   a=ts
   z=a*sv
   pn=exp(lts0+a*bmin+a*a*vs/2+ulogn(-z))
   d=a*vs-sv*exp(ulogp(-z)-ulogn(-z))
   pfl(1)=pn
   do x=1,4
      pfl(1+x)=pn*(pxs(x)+cx(x)*d)
   enddo
   pfl(6)=pn*(bmin+d)
   return
   end subroutine ulflr

   real(kr) function uderl(y,i,dl)
   !-------------------------------------------------------------------
   ! Derivative of y in ln t at point i of the geometric t grid (step
   ! dl): central differences, one-sided at the ends (DLA, IAEA,
   ! 11 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::i
   real(kr)::y(*),dl

   if (i.eq.1) then
      uderl=(y(2)-y(1))/dl
   else if (i.eq.ntl) then
      uderl=(y(ntl)-y(ntl-1))/dl
   else
      uderl=(y(i+1)-y(i-1))/(2*dl)
   endif
   return
   end function uderl

   real(kr) function ulogn(z)
   !-------------------------------------------------------------------
   ! Logarithm of the standard normal distribution function Phi(z),
   ! without underflow for large negative z (DLA, IAEA, 11 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   real(kr)::z
   ! internals
   real(kr)::x

   x=-z/sqrt(2.e0_kr)
   if (x.gt.0) then
      ! erfc(x)=erfc_scaled(x)*exp(-x**2)
      ulogn=log(erfc_scaled(x)/2)-x*x
   else
      ulogn=log(erfc(x)/2)
   endif
   return
   end function ulogn

   real(kr) function ulogp(z)
   !-------------------------------------------------------------------
   ! Logarithm of the standard normal density (DLA, IAEA, 11 Dec 2026).
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   real(kr)::z

   ulogp=-z*z/2-log(2*pi)/2
   return
   end function ulogp

   subroutine useqt(p,tg,ls,pel,pfi,pca,pcx,srmin)
   !-------------------------------------------------------------------
   ! Terms of one (l,J) sequence for the Laplace method on the t grid
   ! tg (DLA, IAEA, 10 Dec 2026): ls = -ln Ts(t) and the partial
   ! exponential moments Px(t) (elastic, fission, capture, other).
   ! Poisson levels (Campbell formula):
   !   ln Ts(t) = -(1/D) int dE <1-exp(-t sigr(E))>
   !   Px(t)    =  (1/D) int dE <sigxr(E) exp(-t sigr(E))>
   ! sigr: Doppler-broadened single-level profile (psi, chi) of one
   ! resonance; <>: Porter-Thomas average of the neutron, fission and
   ! competitive widths (Gx with its degrees of freedom; Gx=0 if they
   ! are 0, as purr).  Nodes: 24 for each width, 16 for the fission
   ! and the competitive widths when both are present.  GOE level repulsion: for the levels in a window of
   ! +-wfd*D, lumped into bins of D/lnfd (weights phi),
   !   Ts = sqrt(det(I - K phi)),  K = (1/D) [[S, D'], [J, S]](x_i-x_j)
   ! (Fredholm determinant of the GOE kernel, Mehta), and the partials
   ! are multiplied by the Palm factor (1/2)[(I-K phi)^-1 K]_jj (both
   ! components) times D.  Levels outside the window: Poisson.
   ! p: D, gJ, <Gn>, Gg, <Gf>, <Gx>, dof n, dof f, phase shift,
   ! 4 pi/k^2 times abundance, Doppler width, dof x.
   ! srmin: most negative single-level total.
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   real(kr)::p(12),tg(lnt),ls(lnt),pel(lnt),pfi(lnt),pca(lnt),pcx(lnt)
   real(kr)::srmin
   ! internals
   integer::im,ip,nun,nuf,nux,nx,nw,l,nn,nf,i,j,k,it,nb,nc,ib,nm,info,jb,i0,i1,ipass
   logical,dimension(:),allocatable::need,done
   logical::lfi,lcx
   real(kr)::d,gj,gn,gg,gf,gx,ps,ab,delta,rho,cos2,sin2
   real(kr)::gmin,gmean,gmax,width,emax,gni,gfj,gt,wt,s0,rew,aimw
   real(kr)::fac,psi,chi,x,sr,cel,cfi,cca,ccx,y,ex,om,tail
   real(kr)::tl,tel,tfi,tca,tcx,h,r,sg,ld,sphi,c,umax,du,u,sgr
   real(kr)::xn(lnwn),wn(lnwn),xf(lnwf),wf(lnwf),xx(lnwf),wx(lnwf)
   ! fission and competitive width factors and weights of the
   ! combined nodes
   real(kr)::fw(lnwf*lnwf),xw(lnwf*lnwf),ww(lnwf*lnwf)
   real(kr)::gxl,w1,w2,w3,w4
   real(kr),dimension(:),allocatable::de,we,si,pal,ph2,z,cr,dlc
   real(kr),dimension(:,:),allocatable::palt
   real(kr),dimension(:,:),allocatable::a,fel,ffi,fca,fcx,phi,kk,am
   integer,dimension(:),allocatable::ipiv
   real(kr),parameter::excap=200.e0_kr
   real(kr)::omv(lnt),excx
   real(kr)::ca(lnt),ce(lnt),cf(lnt),cc(lnt),cx(lnt)
   real(kr),parameter::zero=0

   d=p(1)
   gj=p(2)
   gn=p(3)
   gg=p(4)
   gf=p(5)
   gx=p(6)
   nun=nint(p(7))
   nuf=nint(p(8))
   nux=nint(p(12))
   if (nux.le.0) gx=0
   ps=p(9)
   ab=p(10)
   delta=p(11)
   ls=0
   pel=0
   pfi=0
   pca=0
   pcx=0
   srmin=0
   if (gn.le.zero.or.d.le.zero) return
   rho=1/d
   cos2=cos(2*ps)
   sin2=sin(2*ps)

   !--Porter-Thomas nodes of the neutron, fission and competitive
   !--widths; the fission and competitive ones combined in one list
   call uchi2(nun,lnwn,xn,wn,nn)
   nf=1
   xf(1)=0
   wf(1)=1
   nx=1
   xx(1)=0
   wx(1)=1
   if (gf.gt.zero.and.gx.gt.zero) then
      call uchi2(nuf,lnw3,xf,wf,nf)
      call uchi2(nux,lnw3,xx,wx,nx)
   else if (gf.gt.zero) then
      call uchi2(nuf,lnwf,xf,wf,nf)
   else if (gx.gt.zero) then
      call uchi2(nux,lnwf,xx,wx,nx)
   endif
   nw=0
   do j=1,nf
      do l=1,nx
         nw=nw+1
         fw(nw)=xf(j)
         xw(nw)=xx(l)
         ww(nw)=wf(j)*wx(l)
      enddo
   enddo

   !--energy grid of the profiles (sinh spacing): resolves the
   !--narrowest line and reaches the farthest wing needed
   gmin=huge(gmin)
   gmean=0
   do i=1,nn
      do j=1,nw
         gt=gn*xn(i)+gg+gf*fw(j)+gx*xw(j)
         gmin=min(gmin,gt)
         gmean=gmean+wn(i)*ww(j)*gt
      enddo
   enddo
   gmax=20*gmean
   if (delta.gt.zero) then
      width=0.2e0_kr*min(gmin,delta)
      emax=max(400*max(gmax,delta),2*rmxl*d)
   else
      width=0.2e0_kr*gmin
      emax=max(400*gmax,2*rmxl*d)
   endif
   allocate(de(lnde))
   allocate(we(lnde))
   umax=asinh(emax/width)
   du=2*umax/(lnde-1)
   do k=1,lnde
      u=-umax+(k-1)*du
      de(k)=width*sinh(u)
      we(k)=width*cosh(u)*du
   enddo
   we(1)=we(1)/2
   we(lnde)=we(lnde)/2

   ! limit of exp(-t sigr) where sigr < 0
   excx=exp(excap)
   ! fission and competition terms present
   lfi=gf.gt.zero
   lcx=gx.gt.zero

   !--Porter-Thomas averages on the grid:
   !--a = <1-exp(-t sigr)>, fx = <sigxr exp(-t sigr)>
   allocate(a(ntl,lnde))
   allocate(fel(ntl,lnde))
   allocate(ffi(ntl,lnde))
   allocate(fca(ntl,lnde))
   allocate(fcx(ntl,lnde))
   a=0
   fel=0
   ffi=0
   fca=0
   fcx=0
   ! Lorentz tails beyond +-emax (linear in sigma; chi is odd)
   tl=0
   tel=0
   tfi=0
   tca=0
   tcx=0
   ! loop over the energies outside, so that the columns of the t
   ! grid stay in the cache while the nodes are summed
   do k=1,lnde
      do it=1,ntl
         ca(it)=0
         ce(it)=0
         cf(it)=0
         cc(it)=0
         cx(it)=0
      enddo
      do i=1,nn
         do j=1,nw
            gni=gn*xn(i)
            gfj=gf*fw(j)
            gxl=gx*xw(j)
            gt=gni+gg+gfj+gxl
            wt=wn(i)*ww(j)
            s0=ab*gj*gni/gt
            ! line shapes
            if (delta.gt.zero) then
               call uw(de(k)/delta,gt/(2*delta),rew,aimw)
               fac=sqrt(pi)*gt/(2*delta)
               psi=fac*rew
               chi=fac*aimw
            else
               x=2*de(k)/gt
               psi=1/(1+x*x)
               chi=x/(1+x*x)
            endif
            ! single-level cross sections: the competitive width is
            ! in the total width, but the competitive cross section is
            ! not computed from the parameters (ENDF-6: it is given in
            ! File 3), so the total of the resonance is elastic +
            ! fission + capture (DLA, IAEA, 11 Dec 2026)
            sr=s0*((cos2-gxl/gt)*psi+sin2*chi)
            srmin=min(srmin,sr)
            cel=wt*s0*((cos2-1+gni/gt)*psi+sin2*chi)
            cfi=wt*s0*gfj/gt*psi
            cca=wt*s0*gg/gt*psi
            ccx=0
            ! t points: om = 1-exp(-t sigr) by its series where
            ! |t sigr| < 1e-4, by exp in the first octave, then by the
            ! octave recurrence 1-ex**2 = om*(2-om) (no exp; om is used
            ! while |om| < 0.5, ex**2 otherwise, so no digits are
            ! lost); exp(-t sigr) limited to exp(excap) where sigr < 0
            ! (it grows with t and must not overflow); below 1e-26 it is
            ! zero for all the rest of the grid
            do it=1,ntl
               if (it.le.lpo) then
                  y=-tg(it)*sr
                  if (abs(y).lt.1.e-4_kr) then
                     om=-y*(1+y/2*(1+y/3))
                     ex=1-om
                  else
                     ex=exp(min(y,excap))
                     om=1-ex
                  endif
               else
                  om=omv(it-lpo)
                  if (abs(om).lt.0.5e0_kr) then
                     om=om*(2-om)
                     ex=1-om
                  else
                     ex=(1-om)**2
                     if (ex.gt.excx) ex=excx
                     om=1-ex
                  endif
               endif
               if (ex.lt.1.e-26_kr) then
                  do i0=it,ntl
                     ca(i0)=ca(i0)+wt
                  enddo
                  exit
               endif
               omv(it)=om
               ca(it)=ca(it)+wt*om
               ce(it)=ce(it)+cel*ex
               if (lfi) cf(it)=cf(it)+cfi*ex
               cc(it)=cc(it)+cca*ex
               if (lcx) cx(it)=cx(it)+ccx*ex
            enddo
         enddo
      enddo
      do it=1,ntl
         a(it,k)=ca(it)
         fel(it,k)=ce(it)
         ffi(it,k)=cf(it)
         fca(it,k)=cc(it)
         fcx(it,k)=cx(it)
      enddo
   enddo
   do i=1,nn
      do j=1,nw
         gni=gn*xn(i)
         gfj=gf*fw(j)
         gxl=gx*xw(j)
         gt=gni+gg+gfj+gxl
         wt=wn(i)*ww(j)
         s0=ab*gj*gni/gt
         tail=s0*(gt/2)**2*2/emax
         tl=tl+wt*(cos2-gxl/gt)*tail
         tel=tel+wt*(cos2-1+gni/gt)*tail
         tfi=tfi+wt*gfj/gt*tail
         tca=tca+wt*gg/gt*tail
         tcx=0
      enddo
   enddo

   !--Poisson terms
   do it=1,ntl
      c=0
      do k=1,lnde
         c=c+a(it,k)*we(k)
      enddo
      ls(it)=rho*(c+tg(it)*tl)
   enddo

   !--GOE resummation: bins of D/lnfd over +-wfd*D
   h=d/lnfd
   nb=2*nint(wfd*lnfd)+1
   nc=(nb-1)/2
   nm=2*nb
   allocate(phi(ntl,nb))
   phi=0
   do k=1,lnde
      ib=nint(de(k)/h)+nc+1
      if (ib.ge.1.and.ib.le.nb) then
         do it=1,ntl
            phi(it,ib)=phi(it,ib)+a(it,k)*we(k)
         enddo
      endif
   enddo
   ! kernel K = rho [[S, D'], [J, S]](r), r=(i-j)/lnfd level spacings
   allocate(si(nb))
   call usint(nb,pi/lnfd,si)
   allocate(kk(nm,nm))
   do j=1,nb
      do i=1,nb
         jb=abs(i-j)
         r=real(jb,kr)/lnfd
         if (jb.eq.0) then
            kk(i,j)=rho
            kk(i,nb+j)=0
            kk(nb+i,j)=0
         else
            kk(i,j)=rho*sin(pi*r)/(pi*r)
            ! sign of x_i-x_j (D' and J are odd)
            sgr=1
            if (i.lt.j) sgr=-1
            kk(i,nb+j)=rho*sgr*(pi*r*cos(pi*r)-sin(pi*r))/(pi*r*r)
            kk(nb+i,j)=rho*sgr*(si(jb+1)/pi-0.5e0_kr)
         endif
         kk(nb+i,nb+j)=kk(i,j)
      enddo
   enddo
   allocate(am(nm,nm))
   allocate(ipiv(nm))
   allocate(pal(nb))
   allocate(ph2(nm))
   allocate(z(nm))
   allocate(cr(lnde))
   ! the determinant is computed every lfst-th point of the t grid
   ! (and at the last one), then at all the points of the intervals
   ! where ln det or a Palm factor is not smooth enough (tfre); ln det
   ! and the Palm factors are cubic in ln t at the other points
   ! (DLA, IAEA, 11 Dec 2026)
   allocate(dlc(ntl))
   allocate(palt(nb,ntl))
   allocate(need(ntl))
   allocate(done(ntl))
   need=.false.
   done=.false.
   do it=1,ntl,lfst
      need(it)=.true.
   enddo
   need(ntl)=.true.
   do ipass=1,2
      do it=1,ntl
         if (.not.need(it).or.done(it)) cycle
         done(it)=.true.
         do j=1,nb
            ph2(j)=phi(it,j)
            ph2(nb+j)=phi(it,j)
         enddo
         do j=1,nm
            do i=1,nm
               am(i,j)=-kk(i,j)*ph2(j)
            enddo
            am(j,j)=am(j,j)+1
         enddo
         call ulufac(nm,am,ipiv,sg,ld,info)
         ! resummation not defined (overflow): Poisson there
         dlc(it)=0
         palt(1:nb,it)=1
         if (info.eq.0.and.sg.gt.zero.and.ld.eq.ld.and.&
           abs(ld).lt.huge(ld)) then
            ! ln Ts = (1/2) ln det, minus the first-order (Poisson)
            ! term already in ls
            sphi=0
            do j=1,nb
               sphi=sphi+phi(it,j)
            enddo
            dlc(it)=-(ld/2+rho*sphi)
            ! Palm factor: diagonal of (I-K phi)^-1 K
            do j=1,nm
               call ulurow(nm,am,ipiv,j,z)
               c=udot4(nm,z,kk(1,j))
               if (j.le.nb) then
                  pal(j)=c
               else
                  palt(j-nb,it)=(pal(j-nb)+c)/(2*rho)
               endif
            enddo
         endif
      enddo
      if (ipass.eq.2) exit
      ! intervals to be computed point by point: where the cubic
      ! through the four nearest stride points departs from the
      ! straight line by more than tfre at mid interval (ln det or a
      ! Palm factor); at the ends of the grid, where the change over
      ! the interval exceeds tfre
      i0=1
      do while (i0.lt.ntl)
         i1=min(i0+lfst,ntl)
         if (i1-i0.eq.lfst.and.i0-lfst.ge.1.and.i1+lfst.le.ntl) then
            im=i0-lfst
            ip=i1+lfst
            c=abs(dlc(im)-dlc(i0)-dlc(i1)+dlc(ip))/16
            do j=1,nb
               c=max(c,abs(palt(j,im)-palt(j,i0)-palt(j,i1)&
                 +palt(j,ip))/16)
            enddo
         else
            c=abs(dlc(i1)-dlc(i0))
            do j=1,nb
               c=max(c,abs(palt(j,i1)-palt(j,i0)))
            enddo
         endif
         if (c.gt.tfre) need(i0:i1)=.true.
         i0=i1
      enddo
   enddo
   ! points in between: cubic in ln t through the four nearest stride
   ! points (linear at the ends of the grid)
   i0=1
   do it=2,ntl
      if (done(it)) then
         i0=it
      else
         i1=it
         do while (.not.done(i1))
            i1=i1+1
         enddo
         x=real(it-i0,kr)/(i1-i0)
         im=i0-(i1-i0)
         ip=i1+(i1-i0)
         if (im.ge.1.and.ip.le.ntl) then
            if (done(im).and.done(ip)) then
               ! Lagrange weights at nodes -1, 0, 1, 2
               w1=-x*(x-1)*(x-2)/6
               w2=(x+1)*(x-1)*(x-2)/2
               w3=-(x+1)*x*(x-2)/2
               w4=(x+1)*x*(x-1)/6
               dlc(it)=w1*dlc(im)+w2*dlc(i0)+w3*dlc(i1)+w4*dlc(ip)
               do j=1,nb
                  palt(j,it)=w1*palt(j,im)+w2*palt(j,i0)+w3*palt(j,i1)&
                    +w4*palt(j,ip)
               enddo
               cycle
            endif
         endif
         dlc(it)=dlc(i0)+x*(dlc(i1)-dlc(i0))
         do j=1,nb
            palt(j,it)=palt(j,i0)+x*(palt(j,i1)-palt(j,i0))
         enddo
      endif
   enddo
   do it=1,ntl
      ls(it)=ls(it)+dlc(it)
      ! Palm factor at the profile energies (linear interpolation, 1
      ! outside the window)
      do k=1,lnde
         x=de(k)/h+nc+1
         ib=int(floor(x))
         if (ib.ge.1.and.ib.lt.nb) then
            c=palt(ib,it)+(x-ib)*(palt(ib+1,it)-palt(ib,it))
         else if (ib.eq.nb) then
            c=palt(nb,it)
         else
            c=1
         endif
         cr(k)=min(max(c,1.e-300_kr),1.e300_kr)
      enddo
      sg=0
      c=0
      ex=0
      om=0
      do k=1,lnde
         sg=sg+fel(it,k)*cr(k)*we(k)
         c=c+ffi(it,k)*cr(k)*we(k)
         ex=ex+fca(it,k)*cr(k)*we(k)
         om=om+fcx(it,k)*cr(k)*we(k)
      enddo
      pel(it)=rho*(sg+tel)
      pfi(it)=rho*(c+tfi)
      pca(it)=rho*(ex+tca)
      pcx(it)=rho*(om+tcx)
   enddo
   deallocate(de,we,a,fel,ffi,fca,fcx,phi,si,kk,am,ipiv,pal,ph2,z,cr)
   deallocate(dlc,palt,need,done)
   return
   end subroutine useqt

   subroutine uchi2(nu,n,x,w,nn)
   !-------------------------------------------------------------------
   ! Nodes and weights of a chi-square distribution with nu degrees
   ! of freedom and mean 1 (DLA, IAEA, 10 Dec 2026): Gauss-Legendre
   ! in s=ln x on two panels, [-25,-4] and [-4,3.5], n/2 points each;
   ! the weights are normalized to 1 and the nodes to mean 1.
   ! nu<=0: one node x=1 (fixed width).
   !-------------------------------------------------------------------
   ! externals
   integer::nu,n,nn
   real(kr)::x(n),w(n)
   ! internals
   integer::i,m,ip
   real(kr)::a,sw,sx,lo,hi,s
   real(kr)::y(n/2),wy(n/2)
   real(kr),parameter::s1=-25.e0_kr
   real(kr),parameter::s2=-4.e0_kr
   real(kr),parameter::s3=3.5e0_kr

   if (nu.le.0) then
      nn=1
      x(1)=1
      w(1)=1
      return
   endif
   m=n/2
   nn=2*m
   call ugaul(m,y,wy)
   a=nu/2.e0_kr
   do ip=1,2
      if (ip.eq.1) then
         lo=s1
         hi=s2
      else
         lo=s2
         hi=s3
      endif
      do i=1,m
         s=(hi-lo)/2*y(i)+(hi+lo)/2
         x(i+(ip-1)*m)=exp(s)
         ! chi-square density times the Jacobian dx = x ds
         w(i+(ip-1)*m)=(hi-lo)/2*wy(i)*exp(a*s-a*exp(s))
      enddo
   enddo
   sw=0
   do i=1,nn
      sw=sw+w(i)
   enddo
   sx=0
   do i=1,nn
      w(i)=w(i)/sw
      sx=sx+w(i)*x(i)
   enddo
   do i=1,nn
      x(i)=x(i)/sx
   enddo
   return
   end subroutine uchi2

   subroutine ugaul(n,y,w)
   !-------------------------------------------------------------------
   ! Gauss-Legendre nodes and weights on [-1,1] (Newton iteration on
   ! the Legendre polynomial) (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   integer::n
   real(kr)::y(n),w(n)
   ! internals
   integer::i,j,it
   real(kr)::z,z1,p1,p2,p3,pp

   do i=1,(n+1)/2
      ! initial guess, then Newton iterations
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
         if (abs(z-z1).lt.1.e-15_kr) exit
      enddo
      y(i)=-z
      y(n+1-i)=z
      w(i)=2/((1-z*z)*pp*pp)
      w(n+1-i)=w(i)
   enddo
   return
   end subroutine ugaul

   subroutine usint(n,dx,si)
   !-------------------------------------------------------------------
   ! Sine integral Si(x) at x=(m-1)*dx, m=1..n (Simpson rule with 16
   ! intervals in each step, cumulative) (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::dx,si(n)
   ! internals
   integer::m,i
   real(kr)::h,x0,x,f,s
   integer,parameter::nsp=16

   si(1)=0
   h=dx/nsp
   do m=2,n
      x0=(m-2)*dx
      s=0
      do i=0,nsp
         x=x0+i*h
         if (x.eq.0) then
            f=1
         else
            f=sin(x)/x
         endif
         if (i.eq.0.or.i.eq.nsp) then
            s=s+f
         else if (mod(i,2).eq.1) then
            s=s+4*f
         else
            s=s+2*f
         endif
      enddo
      si(m)=si(m-1)+s*h/3
   enddo
   return
   end subroutine usint

   subroutine ulufac(n,a,ipiv,sg,ld,info)
   !-------------------------------------------------------------------
   ! LU factorization with partial pivoting, P a = L U, in place
   ! (unit lower L).  sg, ld: sign and ln|.| of the determinant;
   ! info=1 if singular (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::n,ipiv(n),info
   real(kr)::a(n,n),sg,ld
   ! internals
   integer::i,j,k,ip
   real(kr)::amx,t,akj

   info=0
   sg=1
   ld=0
   do k=1,n
      ip=k
      amx=abs(a(k,k))
      do i=k+1,n
         if (abs(a(i,k)).gt.amx) then
            amx=abs(a(i,k))
            ip=i
         endif
      enddo
      ipiv(k)=ip
      if (amx.eq.0) then
         info=1
         return
      endif
      if (ip.ne.k) then
         do j=1,n
            t=a(k,j)
            a(k,j)=a(ip,j)
            a(ip,j)=t
         enddo
         sg=-sg
      endif
      if (a(k,k).lt.0) sg=-sg
      ld=ld+log(abs(a(k,k)))
      t=1/a(k,k)
      do i=k+1,n
         a(i,k)=a(i,k)*t
      enddo
      do j=k+1,n
         akj=a(k,j)
         if (akj.ne.0) then
            do i=k+1,n
               a(i,j)=a(i,j)-a(i,k)*akj
            enddo
         endif
      enddo
   enddo
   return
   end subroutine ulufac

   subroutine ulurow(n,a,ipiv,j,z)
   !-------------------------------------------------------------------
   ! Row j of the inverse of the matrix factorized by ulufac:
   ! z = M^-T e_j, from M^T = U^T L^T P (DLA, IAEA, 10 Dec 2026).
   ! The sums use four partial sums (udot4) for speed.
   !-------------------------------------------------------------------
   ! externals
   integer::n,ipiv(n),j
   real(kr)::a(n,n),z(n)
   ! internals
   integer::i,k
   real(kr)::s,t

   ! U^T w = e_j (w(i)=0 for i<j)
   do i=1,j-1
      z(i)=0
   enddo
   z(j)=1/a(j,j)
   do i=j+1,n
      s=udot4(i-j,a(j,i),z(j))
      z(i)=-s/a(i,i)
   enddo
   ! L^T v = w
   do i=n-1,1,-1
      s=udot4(n-i,a(i+1,i),z(i+1))
      z(i)=z(i)-s
   enddo
   ! z = P^T v
   do k=n,1,-1
      i=ipiv(k)
      if (i.ne.k) then
         t=z(k)
         z(k)=z(i)
         z(i)=t
      endif
   enddo
   return
   end subroutine ulurow

   real(kr) function udot4(n,x,y)
   !-------------------------------------------------------------------
   ! Dot product of x(1:n) and y(1:n) with four partial sums (the
   ! compiler does not reorder a single sum) (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::x(n),y(n)
   ! internals
   integer::i,m
   real(kr)::s1,s2,s3,s4

   s1=0
   s2=0
   s3=0
   s4=0
   m=n-mod(n,4)
   do i=1,m,4
      s1=s1+x(i)*y(i)
      s2=s2+x(i+1)*y(i+1)
      s3=s3+x(i+2)*y(i+2)
      s4=s4+x(i+3)*y(i+3)
   enddo
   do i=m+1,n
      s1=s1+x(i)*y(i)
   enddo
   udot4=(s1+s2)+(s3+s4)
   return
   end function udot4

   subroutine uflag(n,ee,e)
   !-------------------------------------------------------------------
   ! Count a point where the etox method is not valid and keep the
   ! first and last energy (DLA, IAEA, 9 Dec 2026).
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::ee(2),e

   n=n+1
   if (n.eq.1) ee(1)=e
   ee(2)=e
   return
   end subroutine uflag

   subroutine uchk(temz)
   !-------------------------------------------------------------------
   ! Messages on the validity of the etox method for this temperature
   ! (DLA, IAEA, 9 Dec 2026).  Messages only: the values are written
   ! as computed (LANL behaviour).
   !-------------------------------------------------------------------
   use util ! provides mess
   ! externals
   real(kr)::temz
   ! internals
   character(60)::strng1,strng2

   if (nsgm.gt.0) then
      write(strng1,'(i6,'' points with sigma0+background <= 0, T='',&
        &1p,e9.2)') nsgm,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (evaluation)'')')&
        esgm(1),esgm(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nyjk.gt.0) then
      write(strng1,'(i6,'' points with overlapping resonances, T='',&
        &1p,e9.2)') nyjk,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (etox not valid)'')')&
        eyjk(1),eyjk(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nrov.gt.0) then
      write(strng1,'(i6,'' e with (Gamma+Delta)/D >'',f4.1,'' (max'',&
        &f6.2,'')'')') nrov,trov,rovg
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' T='',e9.2,&
        &'' (use purr)'')') erov(1),erov(2),temz
      call mess('unresr',strng1,strng2)
   endif
   if (ngrd.gt.0) then
      write(strng1,'(i6,'' parameters outside their energy grid, T='',&
        &1p,e9.2)') ngrd,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (end interval)'')')&
        egrd(1),egrd(2)
      call mess('unresr',strng1,strng2)
   endif
   ! Laplace method: single-level totals below zero present, and
   ! t integral cut (DLA, IAEA, 10 Dec 2026)
   if (nnsl.gt.0) then
      write(strng1,'(i6,'' e with slbw totals < 0 present, T='',&
        &1p,e9.2)') nnsl,temz
      if (smin.eq.0) then
         write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,&
           &'' (not floored)'')') ensl(1),ensl(2)
      else
         write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,&
           &'' (floor smin)'')') ensl(1),ensl(2)
      endif
      call mess('unresr',strng1,strng2)
   endif
   if (nflr.gt.0) then
      write(strng1,'(i6,'' e with the total floored (smin), T='',&
        &1p,e9.2)') nflr,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') eflr(1),eflr(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nflz.gt.0) then
      write(strng1,'(i6,'' e with floor at zero elastic, T='',&
        &1p,e9.2)') nflz,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (as purr)'')')&
        eflz(1),eflz(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nflb.gt.0) then
      write(strng1,'(i6,'' e with floor at the non-elastic bkg, T='',&
        &1p,e9.2)') nflb,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,&
        &'' (above smin)'')') eflb(1),eflb(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nsmr.gt.0) then
      write(strng1,'(i6,'' e with smin reduced, T='',1p,e9.2)')&
        nsmr,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,&
        &'' (limit sigma_ref/10)'')') esmr(1),esmr(2)
      call mess('unresr',strng1,strng2)
   endif
   if (ncut.gt.0) then
      write(strng1,'(i6,'' points with slbw totals < 0, T='',&
        &1p,e9.2)') ncut,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (t cut)'')')&
        ecut(1),ecut(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nsgr.gt.0) then
      write(strng1,'(i6,'' e with no sigma0 in [st/50,10 st], T='',&
        &1p,e9.2)') nsgr,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,'' (add sigma0)'')')&
        esgr(1),esgr(2)
      call mess('unresr',strng1,strng2)
   endif
   if (nneg.gt.0) then
      write(strng1,'(i6,'' points with negative or nan values, T='',&
        &1p,e9.2)') nneg,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4,&
        &'' (partials raised to 1e-6 b)'')') eneg(1),eneg(2)
      call mess('unresr',strng1,strng2)
   endif
   return
   end subroutine uchk

   subroutine intrf(e,gfx,iest,ifst,ne,int,a)
   !-------------------------------------------------------------------
   ! Interpolates fission widths for unresolved representation 1.
   ! Outside the tabulated grid the end interval is used, as purr
   ! (the previous value was kept); counted for a message
   ! (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::iest,ifst,ne,int
   real(kr)::e,gfx
   real(kr)::a(*)
   ! internals
   integer::i,idone,i1,i2

   if (e.lt.a(iest).or.e.gt.a(iest+ne-1)) call uflag(ngrd,egrd,e)
   i=1
   idone=0
   i1=0
   i2=0
   do while (i.lt.ne.and.idone.eq.0)
      i=i+1
      i1=iest+i-1
      i2=ifst+i-1
      if (e.lt.a(i1)) idone=1
   enddo
   call terp1(a(i1-1),a(i2-1),a(i1),a(i2),e,gfx,int)
   return
   end subroutine intrf

   subroutine intr(e,dx,gxx,gnox,ggx,gfx,inow,ne,int,a)
   !-------------------------------------------------------------------
   ! Interpolates energy dependent unresolved resonance parameters.
   ! Outside the tabulated grid the end interval is used, as purr
   ! (the previous values were kept); counted for a message
   ! (DLA, IAEA, 10 Dec 2026).
   !-------------------------------------------------------------------
   use endf ! provides terp1
   ! externals
   integer::inow,ne,int
   real(kr)::e,dx,gxx,gnox,ggx,gfx
   real(kr)::a(*)
   ! internals
   integer::i1,i,i2,idone
   real(kr),parameter::small=1.e-8_kr

   if (e.lt.a(inow).or.e.gt.a(inow+6*(ne-1))) call uflag(ngrd,egrd,e)
   i1=inow
   i2=0
   i=1
   idone=0
   do while (i.lt.ne.and.idone.eq.0)
      i=i+1
      i2=i1+6
      if (e.lt.a(i2)) then
         idone=1
      else
         if (i.lt.ne) i1=i2
      endif
   enddo
   call terp1(a(i1),a(i1+1),a(i2),a(i2+1),e,dx,int)
   ! a competitive width that opens from zero: threshold rule
   ! (DLA, IAEA, 28 Dec 2026)
   call terpgx(a(i1),a(i1+2),a(i2),a(i2+2),e,gxx,int,ethinl)
   call terp1(a(i1),a(i1+3),a(i2),a(i2+3),e,gnox,int)
   call terp1(a(i1),a(i1+4),a(i2),a(i2+4),e,ggx,int)
   call terp1(a(i1),a(i1+5),a(i2),a(i2+5),e,gfx,int)
   if (gxx.lt.small) gxx=0
   if (gfx.lt.small) gfx=0
   return
   end subroutine intr

   subroutine quikw(ax,y,rew,aimw,ki)
   !-------------------------------------------------------------------
   ! Used to calculate chi and xi line shape functions.
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   integer::ki
   real(kr)::ax,y,rew,aimw
   ! internals
   integer::ii,jj,i,j,n
   real(kr)::rpi,aki,x,test,p,q,p2,q2,pq,hp,hq,hq2,hp2
   real(kr)::a1,a2,a3,a4,a5,d1,d2

   real(kr),parameter::break1=36.e0_kr
   real(kr),parameter::break2=144.e0_kr
   real(kr),parameter::break3=10000.e0_kr
   real(kr),parameter::c1=.2752551e0_kr
   real(kr),parameter::c2=2.724745e0_kr
   real(kr),parameter::c3=.5124242e0_kr
   real(kr),parameter::c4=.05176536e0_kr
   real(kr),parameter::c5=1.1283792e0_kr
   real(kr),parameter::zero=0

   rpi=sqrt(pi)
   aki=1
   if (ax.lt.zero) aki=-1
   x=abs(ax)
   test=x*x+y*y
   if (test.lt.break1) then
      ii=int(x*10)
      jj=int(y*10)
      i=ii+2
      j=jj+2
      n=j-1
      p=10*x-ii
      q=10*y-jj
      p2=p*p
      q2=q*q
      pq=p*q
      hp=p/2
      hq=q/2
      hq2=q2/2
      hp2=p2/2
      a1=hq2-hq
      a2=hp2-hp
      a3=1+pq-p2-q2
      a4=hp2-pq+hp
      a5=hq2-pq+hq
      rew=a1*tr(i,n)+a2*tr(i-1,j)+a3*tr(i,j)+a4*tr(i+1,j)&
        +a5*tr(i,j+1)+pq*tr(i+1,j+1)
      if (ki.gt.0) then
         aimw=a1*ti(i,n)+a2*ti(i-1,j)+a3*ti(i,j)+a4*ti(i+1,j)&
           +a5*ti(i,j+1)+pq*ti(i+1,j+1)
         aimw=aimw*aki
      endif
   else if (test.lt.break2) then
      a1=x**2-y**2
      a2=2*x*y
      a3=a2**2
      a4=a1-c1
      a5=a1-c2
      d1=c3/(a4**2+a3)
      d2=c4/(a5**2+a3)
      rew=d1*(a2*x-a4*y)+d2*(a2*x-a5*y)
      if (ki.gt.0) then
         aimw=d1*(a4*x+a2*y)+d2*(a5*x+a2*y)
         aimw=aimw*aki
      endif
   else if (test.lt.break3) then
      a1=(x**2-y**2)*2
      a2=4*x*y
      a4=a1-1
      d1=c5/(a4**2+a2**2)
      rew=d1*(a2*x-a4*y)
      if (ki.gt.0) then
         aimw=d1*(a4*x+a2*y)
         aimw=aimw*aki
      endif
   else
      a1=1/(rpi*test)
      rew=y*a1
      if (ki.gt.0) aimw=x*a1*aki
   endif
   return
   end subroutine quikw

   subroutine ajku(b,st,aj,ak)
   !-------------------------------------------------------------------
   ! Calculates j and k integrals.
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   real(kr)::b,st,aj,ak
   ! internals
   integer::n,ki
   real(kr)::pi2,sqpi,term,ep,y,z,yk,zk,b1,a,a2,c,remj,remk
   real(kr)::x1,z1,x2,z2,x3,z3,x4,z4
   real(kr)::y1,ax,rew,aimw
   real(kr),dimension(8)::xg=(/.095012510e0_kr,.28160355e0_kr,&
     .45801678e0_kr,.61787624e0_kr,.75540441e0_kr,.8656312e0_kr,&
     .94457502e0_kr,.98940093e0_kr/)
   real(kr),dimension(8)::wg=(/.18945061e0_kr,.18260342e0_kr,&
     .16915652e0_kr,.14959600e0_kr,.12462897e0_kr,.09515851e0_kr,&
     .06225352e0_kr,.02715246e0_kr/)
   real(kr),parameter::eps=.0002e0_kr
   real(kr),parameter::zero=0

   pi2=pi/2
   sqpi=sqrt(pi)
   if ((-st/2).lt.log(tiny(1._kr))) then
      term=0
   else
      term=exp(-st/2)
   endif
   ep=(1-term)/eps-b
   if (ep.le.zero) then
      aj=pi2/b
      ak=2*aj
   else
      y=0
      z=0
      yk=0
      zk=0
      y1=st/2
      ki=0
      b1=b/(sqpi*y1)
      a=sqrt((1+b)/b)
      a2=a*a
      c=200/(a*st)
      remj=(pi2-atan(c))/(b*a)
      remk=((1+a2)*remj-(1-a2)*c/((c*c+1)*b*a))/(2*a2)
      do n=1,8
         ax=5*xg(n)+5
         call quikw(ax,y1,rew,aimw,ki)
         x1=1/(1+b1/rew)
         z1=x1*x1/rew
         ax=-5*xg(n)+5
         call quikw(ax,y1,rew,aimw,ki)
         x2=1/(1+b1/rew)
         z2=x2*x2/rew
         ax=45*xg(n)+55
         call quikw(ax,y1,rew,aimw,ki)
         x3=1/(1+b1/rew)
         z3=x3*x3/rew
         ax=-45*xg(n)+55
         call quikw(ax,y1,rew,aimw,ki)
         x4=1/(1+b1/rew)
         z4=x4*x4/rew
         y=y+wg(n)*(x3+x4)
         yk=yk+wg(n)*(z3+z4)
         z=z+wg(n)*(x1+x2)
         zk=zk+wg(n)*(z1+z2)
      enddo
      aj=5*(z+9*y)/y1+remj
      ak=aj+5*b1*(zk+9*yk)/y1+remk
   endif
   return
   end subroutine ajku

   subroutine uwtab
   !-------------------------------------------------------------------
   ! Generate table of complex probability integral w.
   !-------------------------------------------------------------------
   ! internals
   integer::nx,ny,nx1,ny1,i,j
   real(kr)::x0,y0,dx,dy,xi,yj,rwt,aimt
   real(kr)::x(62),y(62)
   real(kr),parameter::tenth=0.1e0_kr

   x0=-tenth
   y0=-tenth
   dx=tenth
   dy=tenth
   nx=62
   ny=62
   y(1)=y0
   nx1=nx-1
   ny1=ny-1
   do i=1,ny1
      y(i+1)=i*dy+y0
   enddo
   x(1)=x0
   do i=1,nx1
      x(i+1)=i*dx+x0
   enddo
   do i=1,nx
      do j=1,ny
         xi=x(i)
         yj=y(j)
         call uw(xi,yj,rwt,aimt)
         tr(i,j)=rwt
         ti(i,j)=aimt
      enddo
   enddo
   return
   end subroutine uwtab

   subroutine uw(rez,aim1,rew,aimw)
   !-------------------------------------------------------------------
   ! Compute complex probability integral w.
   !-------------------------------------------------------------------
   use physics ! provides pi
   ! externals
   real(kr)::rez,aim1,rew,aimw
   ! internals
   integer::kw,k,jsig
   real(kr)::rpi,aimz,abrez,aimf
   real(kr)::r2,ai2,rv,ak,el,h,b,a,tempm,temel,g,c,d
   real(kr)::am,aak,ajtemp,temp4,ajp,pr,pim,amagn
   real(kr)::temp1,temp2,aj,ajsig,sigp,expon,expc,exps
   real(kr)::sig2p,aj4sig,aj4sm1,temp3,tt4,temp7,ref
   real(kr)::tempc,tempd
   real(kr),parameter::c1=1.1283792e0_kr
   real(kr),parameter::c2=1.5e0_kr
   real(kr),parameter::up=1.e15_kr
   real(kr),parameter::dn=1.e-15_kr
   real(kr),parameter::brk1=1.25e0_kr
   real(kr),parameter::brk2=5.0e0_kr
   real(kr),parameter::brk3=1.863636e0_kr
   real(kr),parameter::brk4=4.1e0_kr
   real(kr),parameter::brk5=1.71e0_kr
   real(kr),parameter::brk6=2.89e0_kr
   real(kr),parameter::brk7=1.18e0_kr
   real(kr),parameter::brk8=5.76e0_kr
   real(kr),parameter::brk9=1.5e0_kr
   real(kr),parameter::eps=1.e-7_kr
   real(kr),parameter::zero=0

   rpi=sqrt(pi)
   rew=0
   aimw=0
   aimz=abs(aim1)
   abrez=abs(rez)
   if (abrez+aimz.ne.zero) go to 20
   rew=1
   aimw=0
   return

  20 continue
   r2=rez*rez
   ai2=aimz*aimz
   if (abrez+brk1*aimz-brk2.gt.zero) go to 350
   if (abrez+brk3*aimz-brk4.gt.zero) go to 350
   if (r2+brk5*ai2-brk6.lt.zero) go to 340
   if (r2+brk7*ai2-brk8.ge.zero) go to 340
   if (aimz-brk9.ge.zero) go to 350

  340 continue
   kw=2
   aimz=aim1
   go to 420
  350 continue
   kw=1
   if (aim1.ge.zero) go to 370
   kw=2
   aimz=aim1
   go to 420
   ! wa is obtained from asymtotic series
  370 continue
   rv=2*(r2-ai2)
   ak=4*rez*aimz
   el=ak
   h=0
   b=0
   a=0
   tempm=0
   temel=0
   g=1
   c=-c1*aimz
   d=c1*rez
   am=rv-1
   aak=1
   k=0
  380 continue
   ajtemp=2*aak
   temp4=(1-ajtemp)*ajtemp
   ajp=rv-(4*aak+1)
   go to 480
  390 continue
   aak=aak+1
   k=k+1
   pr=rew
   pim=aimw
   amagn=tempm**2+temel**2
   rew=(tempc*tempm+tempd*temel)/amagn
   aimw=(tempm*tempd-temel*tempc)/amagn
   if (abs(rew-pr).ge.eps) go to 380
   if (abs(aimw-pim).ge.eps) go to 380
   return
   ! wt is obtained from taylor series
  420 continue
   temp1=r2+ai2
   temp2=2*temp1*temp1
   aj=-(r2-ai2)/temp2
   ak=2*rez*aimz/temp2
   c=0
   b=0
   ajsig=0
   d=0
   jsig=0
   g=0
   h=0
   el=0
   a=1
   am=1
   sigp=c2
   expon=exp(temp2*aj)
   expc=expon*cos(temp2*ak)
   exps=-expon*sin(temp2*ak)
   sig2p=2*sigp
  430 continue
   aj4sig=4*ajsig
   aj4sm1=aj4sig-1
   temp3=1/(aj4sm1*(aj4sig+3))
   tt4=sig2p*(2*ajsig-1)
   temp4=tt4/(aj4sm1*(aj4sig+1)*(aj4sig-3)*aj4sm1)
   ajp=aj+temp3
   go to 480
  440 continue
   ajsig=ajsig+1
   jsig=jsig+1
   temp7=rpi*(am*am+el*el)
   ref=(aimz*(c*am+d*el)-rez*(am*d-c*el))/temp7/temp1
   aimf=(aimz*(am*d-c*el)+rez*(c*am+d*el))/temp7/temp1
   pr=rew
   pim=aimw
   rew=expc-ref
   aimw=exps-aimf
   if (abs(rew-pr).ge.eps) go to 470
   if (abs(aimw-pim).ge.eps) go to 470
   return
  470 continue
   sig2p=2*ajsig
   go to 430
  480 continue
   tempc=ajp*c+temp4*a-ak*d
   tempd=ajp*d+temp4*b+ak*c
   temel=ajp*el+temp4*h+ak*am
   tempm=ajp*am+temp4*g-ak*el
   a=c
   b=d
   g=am
   h=el
   c=tempc
   d=tempd
   am=tempm
   el=temel
   if ((abs(tempm)+abs(temel)-up).lt.zero) go to 500
   c=dn*c
   d=dn*d
   am=dn*am
   el=dn*el
   tempc=dn*tempc
   tempd=dn*tempd
   tempm=dn*tempm
   temel=dn*temel
   go to 520
  500 continue
   if ((abs(tempm)+abs(temel)-dn).gt.zero) go to 520
   c=up*c
   d=up*d
   am=up*am
   el=up*el
   tempc=up*tempc
   tempd=up*tempd
   tempm=up*tempm
   temel=up*temel
  520 continue
   go to (390,440,530),kw
  530 continue
   return
   end subroutine uw

end module unresm

