module unresm
   ! module to provide unresr for NJOY2016
   use locale
   implicit none
   private
   public unresr

   !global variables for unresr
   integer::nendf,nin,nout,nscr
   integer,parameter::nmtx=5
   integer::nunr,matd,nsigz,mtx(nmtx),npnts(nmtx)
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
   integer::nsgm,nyjk,nneg
   real(kr)::esgm(2),eyjk(2),eneg(2)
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
   integer,parameter::maxeunr=150
   ! method for the self-shielded cross sections (input iurm; DLA,
   ! IAEA, 10 Dec 2026): 0 etox (LANL), 1 Laplace (exponential
   ! moments with GOE level statistics, no ladder sampling)
   integer::iurm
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
   integer::nflr,nsmr
   real(kr)::eflr(2),esmr(2)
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
   !       determinant is computed at every point of the interval
   real(kr),parameter::tfre=1.e-2_kr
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
   !           2, 3, 4 = Laplace plus 2, 3, 4 probability bands
   !               (not yet implemented)
   !           iurm=1 messages: energies where single-level totals
   !           below zero are present in the model and, with smin=0,
   !           points (energy, sigma0) where the t integral is cut at
   !           the minimum of its integrand (equivalent floor)
   !   smin    minimum total cross section, iurm=1 only (default=0.02)
   !           (DLA, IAEA, 11 Dec 2026), as purr smin: the part of the
   !           distribution of the total below smin is put at smin, the
   !           difference is added to the elastic.
   !           smin > 0: fraction of min(sigma_t,inf, sigma_pot),
   !                     smin <= 0.1 (larger values reset to 0.1)
   !           smin < 0: value |smin| in barns, reduced at each
   !                     energy to min(sigma_t,inf, sigma_pot)/10
   !                     if larger
   !           smin = 0: no floor (t integral cut, see above)
   !       card 2 is read as one line: the values after matd are
   !       optional also without a closing slash
   ! card 3
   !   temp    temperatures in Kelvin (including zero)
   ! card 4
   !   sigz    sigma zero values (including infinity)
   !       cards 2, 3, 4 must be input for each material desired
   !       matd=0/ terminates execution of unresr.
   ! checks (no input; DLA, IAEA, 10 Dec 2026): the energy-dependent
   ! parameters are interpolated with the INT law of the evaluation
   ! (it was forced to 2; purr uses it) and with the end interval
   ! outside their grid (the previous values were kept); l up to 4
   ! (ENDF-6 manual, Appendix D); degrees of freedom above 4 and more
   ! than 150 energies stop with an error.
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
   real(kr)::time,temz,za,awr,ez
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
   integer,parameter::maxscr=1000
   integer,parameter::maxarry=10000

   !--initialize
   nscr=10
   nsh=0
   mtx(1)=1
   mtx(2)=2
   mtx(3)=18
   mtx(4)=19
   mtx(5)=102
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
   ! card 2 read as a line and closed with a slash, so that the new
   ! fifth value is optional also on cards without a slash
   ! (DLA, IAEA, 10 Dec 2026)
   read(nsysi,'(a)') card2
   i=len_trim(card2)
   card2(i+2:i+2)='/'
   read(card2,*) matd,ntemp,nsigz,iprint,iurm,smin
   if (matd.eq.0) go to 400
   if (iurm.ge.1.and.smin.gt.fmaxr) then
      write(strng1,'(''smin='',1p,e10.3,'' above 0.1'')') smin
      call mess('unresr',strng1,'reset to 0.1 (fraction of sigma_ref)')
      smin=fmaxr
   endif
   if (iurm.lt.0.or.iurm.gt.4) call error('unresr',&
     'illegal iurm',' ')
   if (iurm.ge.2) call error('unresr',&
     'iurm=2-4 (probability bands) not yet implemented',' ')
   if (allocated(temp)) then
      deallocate(temp)
      deallocate(sigz)
      deallocate(sigu)
   endif
   allocate(temp(ntemp))
   allocate(sigz(nsigz))
   allocate(sigu(5,nsigz))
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
           &''   smin: floor of the total cross section, as purr. The''/&
           &''   part of the distribution of the total below the floor''/&
           &''   is put at the floor and the difference is added to the''/&
           &''   elastic. It is found from the saddle point ts of the''/&
           &''   transform (tilted mean of the total equal to the floor,''/&
           &''   gaussian tilted distribution around it), so that only''/&
           &''   t<=ts is used; beyond ts the transform is dominated by''/&
           &''   the single-level totals below zero (interference''/&
           &''   minima). A message gives the energies concerned.'')')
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
   endif

   !--loop over requested temperatures
   do 320 it=1,ntemp
   temz=temp(it)
   call timer(time)
   write(nsyso,'(/&
     &'' mat = '',i4,3x,'' temp = '',1p,e10.3,37x,0p,f8.1,''s'')')&
     matd,temz,time

   !--read resonance parameters from file 2 on endf tape.
   !--read background cross sections from file 3
   do i=1,nmtx
      npnts(i)=0
   enddo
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
   call findf(matd,3,1,nendf)
   allocate(sb(nunr,4))
   call rdunf3(eunr,sb,nunr,scr)
   ! lssf=1: file 3 total against its components, as purr, for both
   ! methods (DLA, IAEA, 12 Dec 2026)
   if (lssf.gt.0) call ulssf1(eunr,sb,nunr,scr)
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

   !--compute unresolved resonance cross-sections
   !--for all grid points and values of sigma zero.
   nsgm=0
   nyjk=0
   nneg=0
   ngrd=0
   nrov=0
   rovg=0
   ncut=0
   nnsl=0
   nflr=0
   nsmr=0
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
      call unresl(ez,temz,sigz,nsigz,bkgz,sigu,arry)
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
   ! etox validity messages (DLA, IAEA, 9 Dec 2026)
   call uchk(temz)
   if (nin.eq.0) go to 310
   if (nout.eq.0) go to 310

   !--check for previous mt152
   new=1
   call findf(matd,2,151,nin)
   call tosend(nin,0,0,scr)
   call contio(nin,0,0,scr,nb,nw)
   if (mth.eq.152) new=0
   call findf(matd,1,451,nin)

   !--write new pendf tape
   call contio(nin,0,0,scr,nb,nw)
   if (iverf.lt.5) then
      nx=n2h
      if (nx.gt.0.and.new.gt.0) scr(6)=scr(6)+1
   endif
   call contio(0,nout,0,scr,nb,nw)
   if (iverf.ge.5) call contio(nin,nout,0,scr,nb,nw)
   if (iverf.eq.6) call contio(nin,nout,0,scr,nb,nw)
   call hdatio(nin,0,0,scr,nb,nw)
   scr(1)=temz
   if (iverf.ge.5) then
      nx=n2h
      if (nx.gt.0.and.new.gt.0) scr(6)=scr(6)+1
   endif
   call hdatio(0,nout,0,scr,nb,nw)
   do while (nb.ne.0)
      call moreio(nin,nout,0,scr,nb,nw)
   enddo
   nw=nx
   if (nw.ne.0) then
      nc=6*nx+6
      allocate(c(nc))
      nd=6*nx
      allocate(d(nd))
      call dictio(nin,0,0,d,nb,nw)
      j=0
      newmat=0
      ncds=2+(nint(b(11))-1)/6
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
         j=j+6
      enddo
      nwd=j/6
      call dictio(0,nout,0,c,nb,nwd)
      deallocate(d)
      deallocate(c)
   endif
   ! copy through file 2, mt 151
   call tofend(nin,nout,0,scr)
   call tosend(nin,nout,0,scr)
   if (new.eq.0) call tosend(nin,0,0,scr)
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
      awri=c1h
      ll=l1h
      njs=n2h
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
            call moreio(nendf,0,0,scr(loc),nb,nw)
            loc=loc+nw
         enddo
         ne=n2h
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
               if (scr(jnow+k).le.zero) scr(jnow+k)=small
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
   !--------------------------------------------------------------------
   use endf ! provides contio,gety1

   ! external
   integer::nunr
   real(kr)::eunr(nunr),sb(nunr,4),scr(*)
   ! internals
   integer::nb,nw,ix,kx,ie,idis,np
   real(kr)::sig,e,enext,bkg
   real(kr),parameter::up=1.00001e0_kr
   real(kr),parameter::dn=0.99999e0_kr

   ix=1
  100 continue
   call contio(nendf,0,0,scr,nb,nw)
  105 continue
   kx=ix
   if (mtx(ix).gt.18) kx=ix-1
   if (mth.lt.mtx(ix)) go to 120
   if (mth.eq.mtx(ix)) go to 130
   ! reaction absent: zero background; not for mt19, which shares the
   ! fission slot with mt18: when mt19 was absent (mt18 only, e.g.
   ! ENDF/B-VIII.1 Pu-241, U-235) the mt18 values were erased
   ! (DLA, IAEA, 11 Dec 2026)
   if (mtx(ix).ne.19) then
      do ie=1,nunr
         sb(ie,kx)=0
      enddo
   endif
   go to 160
  120 continue
   call tosend(nendf,0,0,scr)
   go to 100
  130 continue
   if (mtx(ix).eq.19) go to 150
   e=0
   call gety1(e,enext,idis,bkg,nendf,scr)
   np=nint(scr(6))
   npnts(ix)=np
   do ie=1,nunr
      e=abs(eunr(ie))
      if (ie.eq.1) e=up*e
      if (ie.eq.nunr) e=dn*e
      call gety1(e,enext,idis,sig,nendf,scr)
      sb(ie,kx)=sig
   enddo
   call tosend(nendf,0,0,scr)
   go to 160
  150 continue
   npnts(ix)=npnts(ix-1)
  160 continue
   ix=ix+1
   if (ix.gt.nmtx) go to 170
   if (mtx(ix).eq.mth) go to 105
   if (mtx(ix).gt.mth) go to 100
   go to 160
  170 continue
   return
   end subroutine rdunf3

   subroutine ulssf1(eunr,sb,nunr,scr)
   !--------------------------------------------------------------------
   ! LSSF=1, both methods: check of the file-3 total against its
   ! components on the unresolved grid, as purr (rdf3un) (DLA, IAEA,
   ! 12 Dec 2026).  The other reactions (total - elastic - fission -
   ! capture) are a background of the total only where a competitive
   ! reaction is open: a reaction of file 3 other than 1, 2, 3, 18, 19,
   ! 102 with threshold below the top of the unresolved range, and
   ! from the first energy where the other reactions are positive.
   ! Elsewhere the total is set to the sum of its components (as the
   ! total reconstructed by reconr in the pendf tape, to whose file 3
   ! the self-shielding factors are applied) and a message is given
   ! (evaluation issue: e.g. ENDF/B-VIII.1 Pu-240 at 30-40 keV, below
   ! the inelastic threshold, total above its components by 0.4 b).
   ! A total below its components is also reported.
   !--------------------------------------------------------------------
   use util ! provides mess
   use endf ! provides contio,gety1,findf
   ! externals
   integer::nunr
   real(kr)::eunr(nunr),sb(nunr,4),scr(*)
   ! internals
   integer::nb,nw,idis,ie,icx,ncomp
   real(kr)::e,enext,y,sigx,total,ecomp
   character(60)::strng1,strng2
   real(kr),parameter::up=1.00001e0_kr
   real(kr),parameter::small=1.e-5_kr
   real(kr),parameter::tol=1.e-6_kr

   !--competitive reactions: thresholds of file 3 (same reactions as
   !--purr: not the redundant sums, not 18, 19, 102)
   ncomp=0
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
         if (up*enext.lt.eunr(nunr)) ncomp=ncomp+1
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

   !--total against its components
   do ie=1,nunr
      total=sb(ie,1)
      sigx=sb(ie,1)-sb(ie,2)-sb(ie,3)-sb(ie,4)
      if (sigx.gt.tol*total) then
         if (ncomp.eq.0) then
            write(strng1,'(''total xs greater than its components at e=''&
              &,1p,e12.4)') eunr(ie)
            write(strng2,'(''check evaluation file'')')
            call mess('unresr',strng1,strng2)
            sb(ie,1)=total-sigx
         else if (eunr(ie).lt.ecomp) then
            write(strng1,'(''total xs greater than its components at e=''&
              &,1p,e12.4)') eunr(ie)
            write(strng2,'(''check evaluation file below competition'')')
            call mess('unresr',strng1,strng2)
            sb(ie,1)=total-sigx
         endif
      else
         if (sigx.lt.-tol*total) then
            write(strng1,'(''total xs less than its components at e=''&
              &,1p,e12.4)') eunr(ie)
            write(strng2,'(''check evaluation file'')')
            call mess('unresr',strng1,strng2)
         endif
         sb(ie,1)=total-sigx
      endif
   enddo
   return
   end subroutine ulssf1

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
   integer::ntempu,ispot,is,ks,i,isect,mode,inow,nls,lfw
   integer::ne,iest,itp,l,njs,ll,j,ifst,intl,int,is0,kx
   integer::mu,nu,lu,nqf,nqn,nqx,kf,kn,kl,iro,ip,ir,idx
   integer::kkx,ns,knm1,ksp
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
   call uunfac(ll,rho,rhoc,one,vl,ps)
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
   if (iurm.ge.1) then
      call ulapl(e,ks,sqp,sigbkg,spot,sig0,nsig0,sigu)
      do is=1,nsig0
         if (minval(sigu(1:5,is)).lt.zero.or.&
           any(sigu(1:5,is).ne.sigu(1:5,is))) call uflag(nneg,eneg,e)
      enddo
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
      ! negative or undefined values (DLA, IAEA, 9 Dec 2026)
      if (minval(sigu(1:5,is)).lt.zero.or.&
        any(sigu(1:5,is).ne.sigu(1:5,is))) call uflag(nneg,eneg,e)
   enddo
  260 continue
   ! overlapping resonances: largest indicator of the sequences with
   ! at least 5% of the largest strength (DLA, IAEA, 10 Dec 2026)
   smx=maxval(sks(1:ks))
   rovmx=0
   do i=1,ks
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
   real(kr)::f,fel,ffi,fca,fcx,f2,ft2,srmin,sm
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
      do i=1,ntl
         px(i,1)=pel(i)
         px(i,2)=pfi(i)
         px(i,3)=pca(i)
         px(i,4)=pcx(i)
      enddo
      call ulflr(bmin,tg,lt,px,ptot,lflr,lts,pmu,pfl)
      if (lflr) call uflag(nflr,eflr,e)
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

   !--t integrals for each sigma0
   do is=1,nsig0
      s=sig0(is)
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
         fel=h*r0*pmu(1,1)+gt*pmu(1,ntl)
         ffi=h*r0*pmu(2,1)+gt*pmu(2,ntl)
         fca=h*r0*pmu(3,1)+gt*pmu(3,ntl)
         fcx=h*r0*pmu(4,1)+gt*pmu(4,ntl)
         ft2=h2*r0*sum(pmu(1:4,1))+gt2*sum(pmu(1:4,ntl))
         do i=2,ntl
            h=(tg(i)-tg(i-1))/2
            f=f+h*(g0(i)+g0(i-1))
            fel=fel+h*(pmu(1,i)*g0(i)+pmu(1,i-1)*g0(i-1))
            ffi=ffi+h*(pmu(2,i)*g0(i)+pmu(2,i-1)*g0(i-1))
            fca=fca+h*(pmu(3,i)*g0(i)+pmu(3,i-1)*g0(i-1))
            fcx=fcx+h*(pmu(4,i)*g0(i)+pmu(4,i-1)*g0(i-1))
            f2=f2+h*(tg(i)*g0(i)+tg(i-1)*g0(i-1))
            ft2=ft2+h*(tg(i)*sum(pmu(1:4,i))*g0(i)&
              +tg(i-1)*sum(pmu(1:4,i-1))*g0(i-1))
         enddo
         ! part below bmin: probability pfl(1), means of the partials
         ! pfl(2:5) and of the total pfl(6) there
         w=1/(bmin+s)
         f=f+pfl(1)*w
         f2=f2+pfl(1)*w*w
         fel=fel+(pfl(2)+bmin*pfl(1)-pfl(6))*w
         ffi=ffi+pfl(3)*w
         fca=fca+pfl(4)*w
         fcx=fcx+pfl(5)*w
         ft2=ft2+bmin*pfl(1)*w*w
         sigu(1,is)=(fel+ffi+fca+fcx)/f
         sigu(2,is)=fel/f
         sigu(3,is)=ffi/f
         sigu(4,is)=fca/f
         sigu(5,is)=ft2/f2
         cycle
      endif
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
      fel=h*pel(1)
      ffi=h*pfi(1)
      fca=h*pca(1)
      fcx=h*pcx(1)
      f2=h2
      ft2=h2*ptot(1)
      ! end of the integration: tg(kc), or at a cut the minimum of
      ! ln(integrand) located by a parabola through the three points
      ! around it (uniform in ln t), so that the result does not depend
      ! on where the grid points fall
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
      ! trapezoidal rule on the t grid up to tg(j0)
      do i=2,j0
         h=(tg(i)-tg(i-1))/2
         f=f+h*(g0(i)+g0(i-1))
         fel=fel+h*(pel(i)*g0(i)+pel(i-1)*g0(i-1))
         ffi=ffi+h*(pfi(i)*g0(i)+pfi(i-1)*g0(i-1))
         fca=fca+h*(pca(i)*g0(i)+pca(i-1)*g0(i-1))
         fcx=fcx+h*(pcx(i)*g0(i)+pcx(i-1)*g0(i-1))
         f2=f2+h*(tg(i)*g0(i)+tg(i-1)*g0(i-1))
         ft2=ft2+h*(tg(i)*ptot(i)*g0(i)+tg(i-1)*ptot(i-1)*g0(i-1))
      enddo
      ! and from tg(j0) to tend, the integrands linear in t
      if (tend.gt.tg(j0).and.j0.lt.ntl) then
         i=j0+1
         w=(tend-tg(j0))/(tg(i)-tg(j0))
         h=(tend-tg(j0))/2
         f=f+h*(2*g0(j0)+w*(g0(i)-g0(j0)))
         fel=fel+h*(2*pel(j0)*g0(j0)+w*(pel(i)*g0(i)-pel(j0)*g0(j0)))
         ffi=ffi+h*(2*pfi(j0)*g0(j0)+w*(pfi(i)*g0(i)-pfi(j0)*g0(j0)))
         fca=fca+h*(2*pca(j0)*g0(j0)+w*(pca(i)*g0(i)-pca(j0)*g0(j0)))
         fcx=fcx+h*(2*pcx(j0)*g0(j0)+w*(pcx(i)*g0(i)-pcx(j0)*g0(j0)))
         f2=f2+h*(2*tg(j0)*g0(j0)+w*(tg(i)*g0(i)-tg(j0)*g0(j0)))
         ft2=ft2+h*(2*tg(j0)*ptot(j0)*g0(j0)&
           +w*(tg(i)*ptot(i)*g0(i)-tg(j0)*ptot(j0)*g0(j0)))
      endif
      ! counted when the integrand at the minimum is not negligible
      if (cut.and.g0(kc).gt.tcut*gmx) call uflag(ncut,ecut,e)
      ! total as the sum of the partials
      sigu(1,is)=(fel+ffi+fca+fcx)/f
      sigu(2,is)=fel/f
      sigu(3,is)=ffi/f
      sigu(4,is)=fca/f
      sigu(5,is)=ft2/f2
   enddo
   return
   end subroutine ulapl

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
   if (nneg.gt.0) then
      write(strng1,'(i6,'' points with negative or nan values, T='',&
        &1p,e9.2)') nneg,temz
      write(strng2,'(''e='',1p,e11.4,'' to'',e11.4)') eneg(1),eneg(2)
      call mess('unresr',strng1,strng2)
   endif
   return
   end subroutine uchk

   subroutine uunfac(l,rho,rhoc,amun,vl,ps)
   !-------------------------------------------------------------------
   ! Calculates the penetrability factor (vl) and phase shift (ps).
   !-------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::l
   real(kr)::rho,rhoc,amun,vl,ps
   ! locals
   real(kr)::r2,r4

   r2=rho*rho
   if (l.eq.0) then
      vl=amun
      ps=rhoc
   else if (l.eq.1) then
      vl=amun*r2/(1+r2)
      vl=amun*r2/(1+r2)
      ps=rhoc-atan(rhoc)
   else if (l.eq.2) then
      r4=r2*r2
      vl=amun*r4/(9+3*r2+r4)
      ps=rhoc-atan(3*rhoc/(3-rhoc*rhoc))
   else if (l.eq.3) then
      ! l=3 (f wave) was computed with the l=2 formulas; ENDF-6
      ! manual, Appendix D, eqs. D.12 and D.13 (DLA, IAEA, 10 Dec 2026)
      r4=r2*r2
      vl=amun*r4*r2/(225+45*r2+6*r4+r4*r2)
      ps=rhoc-atan(rhoc*(15-rhoc*rhoc)/(15-6*rhoc*rhoc))
   else if (l.eq.4) then
      ! l=4 (g wave), as in the ENDF-6 manual, Appendix D (R-matrix
      ! penetrability and phase shift, same formulas); no evaluated
      ! file with l=4 unresolved sequences is known (DLA, IAEA, 10 Dec
      ! 2026); shift factor (not used here):
      ! s4=-(44100+4725 r2+270 r4+10 r6)/(11025+1575 r2+135 r4+10 r6+r8)
      r2=rho*rho
      r4=r2*r2
      vl=amun*r4*r4/(11025+1575*r2+135*r4+10*r4*r2+r4*r4)
      ps=rhoc-atan(rhoc*(105-10*rhoc*rhoc)/(105-45*rhoc*rhoc+rhoc**4))
   else
      call error('uunfac','unresolved l above 4',&
        'not available (ENDF-6 manual, Appendix D)')
   endif
   return
   end subroutine uunfac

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
   call terp1(a(i1),a(i1+2),a(i2),a(i2+2),e,gxx,int)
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

