module gaspm
   ! provides subroutine gaspr for NJOY2016
   use locale
   implicit none
   private
   public gaspr
   ! yield tables that are sums of other tables (mf6/mt5 totals, a
   ! particle given in several subsections): location of the sum in
   ! six, and its components (location in six, coefficient).  At the
   ! mt1 points every component is interpolated with its own law.
   ! (DLA, IAEA, 22 Dec 2026)
   integer,parameter::nsmx=1000,ncsmx=20000
   integer::nsum=0,ncomp=0
   integer::sumk(nsmx),sum0(nsmx),sumn(nsmx),cmpk(ncsmx)
   real(kr)::cmpc(ncsmx)
contains

   subroutine gaspr
   !-------------------------------------------------------------------
   !
   ! Add gas production reactions (mt203-207) to the pendf tape.
   ! Any old gas sections on the input pendf tape are deleted.
   ! The directory is updated to show the new reactions.
   ! This module can be run anywhere in the pendf preparation
   ! sequence as long as it is somewhere after broadr.
   !
   ! If the input pendf tape omits mt103 to mt107, but it does
   ! have the corresponding charged-particle cross sections, they
   ! are processed and will appear in the appropriate mt20x section.
   !
   !---input specifications (free format)--------------------------
   !
   ! card 1
   !    nendf    unit for endf tape
   !    nin      unit for input pendf tape
   !    nout     unit for output pendf tape
   !    idec     decay of unstable light residuals, all reactions
   !             (optional, default=0)
   !             (numbering of 0/1 swapped on 23 Oct 2026 so that the
   !             default is the prompt break-up of NJOY2016 (LANL),
   !             DLA, IAEA)
   !             0 = prompt break-up only
   !             1 = prompt break-up and beta-delayed decays
   !                 (total gas production)
   !             2 = no residual decays; the particles defined by the
   !                 mt number, the lr flags and the mf6 yields of
   !                 lr=1 levels and mt5 are kept
   !             3 = acer-equivalent production (as acer builds it):
   !                 all light-particle subsections of file 6 with
   !                 their yields; file-4 two-body levels mt600-648,
   !                 650-698, 700-748, 750-798, 800-848 and neutron
   !                 capture on targets up to He-3: one particle per
   !                 reaction (the first of p,d,t,He-3,He-4 among the
   !                 emitted particle and the light residual, Be-8 as
   !                 He-4); no lr flags, no residual decays; mt103-107
   !                 replaced by their levels when present.  For the
   !                 comparison with the acer particle production.
   !    mt5opt   treatment of the unstable residuals given in mf6/mt5
   !             (optional, default=0; used only if idec.le.1)
   !             (renumbered on 23 Oct 2026: 0 = LANL, DLA, IAEA)
   !             0 = never decay the residuals in mt5 (NJOY2016, LANL)
   !             1 = automatic: decided once per material from the
   !                 charge balance of the mf6/mt5 yields,
   !                 RZ(E) = sum_i Y_i(E)*Z_i / (Z_target+Z_proj).
   !                 If RZ.le.1+tol at every energy (tol=0.05) the
   !                 residuals are decayed (warning if RZ.lt.1-tol
   !                 somewhere: incomplete product list).  If RZ.gt.
   !                 1+tol anywhere the light-particle yields are
   !                 assumed to include the decay products already and
   !                 the residuals are not decayed (warning).
   !             2 = always decay the residuals (as selected by idec)
   !    tolgr    common grid of the output tape (optional, default=0)
   !             (DLA, IAEA, 25 Dec 2026)
   !             0 = the gas sections are written at the energies of
   !                 mt1 of the input tape; no node is added
   !             >0 = tolerance: nodes are added to the grid of the
   !                 tape so that mt203-207 are linearly interpolable
   !                 within tolgr (relative to the value, with a floor
   !                 of 1e-6 of the largest value of the section at
   !                 and above the energy): the energies of the yield
   !                 tables of File 6 that are not nodes of the tape
   !                 (both sides of their steps) and the nodes needed
   !                 between them.  All the sections of Files 3, 10,
   !                 13 and 23 of the tape (the files that reconr
   !                 writes on its union grid) are written on the
   !                 common grid, with the lin-lin value at the nodes
   !                 added.  If no node is needed the tape is written
   !                 as with tolgr=0.  The option is meant for runs
   !                 without heatr: after heatr with its tolgr few or
   !                 no nodes are needed.
   !    The defaults (idec=0, mt5opt=0) are the NJOY2016.80 (LANL)
   !    behavior: prompt break-up (Be-8) in the explicit reactions,
   !    mt5 residuals not decayed; the IAEA version also breaks up the
   !    other prompt-unstable light residuals (B-9, He-5, Li-5, H-4,
   !    Li-4, Be-6, B-7).  The total gas production (prompt and
   !    beta-delayed, mt5 residuals decayed where the mf6/mt5 yields
   !    are balanced) is idec=1, mt5opt=1.
   !
   ! Unstable light residuals:
   !    prompt break-up: Be-8 -> 2a;  B-9 -> p+2a;  He-5 -> n+a;
   !       Li-5 -> p+a;  H-4 -> t+n;  Li-4 -> p+He-3;  Be-6 -> 2p+a;
   !       B-7 -> 3p+a;  H-5 -> t+2n;  H-6 -> t+3n;  H-7 -> t+4n
   !       (H-5 to H-7 added, DLA, IAEA, 10 Nov 2026c)
   !    beta-delayed:    Li-8 (beta-, 0.84 s) -> 2a;
   !       B-8 (beta+, 0.77 s) -> 2a;
   !       Li-9 (beta-, 0.18 s) -> 50.8% n+2a  (1.016 a/decay)
   !       Li-10 (unbound) -> n + Li-9 at once (no gas particle), then
   !       as Li-9: counted with the beta-delayed decays (DLA, IAEA,
   !       25 Dec 2026)
   !
   ! Revision of 22 Dec 2026 (DLA, IAEA):
   !    - levels mt600-849 of a family with a break-up flag (lr=1 or
   !      22-36) are used instead of mt103-107 (idec 0-2); before,
   !      levels were always skipped (NJOY2016.80 the same)
   !    - directory: NC of mt203-207 counts the 3 header records
   !    - a File 6 yield table that ends (starts) with a non-zero yield
   !      inside the range of the other tables summed with it: step to
   !      zero in the sum (was a ramp to the next point), message
   !    - no repeated energy at the gas threshold when the threshold is
   !      a rounding unit below the first mt1 point
   !    - mf6/mt5 yields read directly into the yield storage (the
   !      10000-word work array overflowed with long tables); message
   !      for yield tables with interpolation laws other than lin-lin
   !    - every yield is used with its own interpolation law at the
   !      mt1 points, also in the sums of several yield tables (mf6/mt5
   !      totals, a particle in several subsections), which were
   !      interpolated lin-lin between the points of their union grid
   !
   ! Revision of 25 Dec 2026 (DLA, IAEA):
   !    - common grid option tolgr (card 1)
   !    - a repeated energy of mt1 (a step given on a text tape) is
   !      written with its two sides; before, once with the values of
   !      the upper side (NJOY2016.80 the same)
   !    - File 6 yield tables of an exclusive reaction (lr=1 levels,
   !      idec=3) that do not cover the range of the reaction: first or
   !      last yield used outside the table, with a message (the rule
   !      of heatr, groupr and acer)
   !    - message when the input tape has mt203-207 (replaced)
   !    - Li-10 (JEFF-4.0 Be-10, FENDL-3.2d C-13) in the table of the
   !      unstable residuals, with the beta-delayed decays (idec=1)
   !    - mf6/mt5 balance in the listing and in the messages: numbers
   !      with exponent when they do not fit the fixed format
   !
   ! (IAEA, D. Lopez Aldama, dlopezaldama@gmail.com)
   !-------------------------------------------------------------------
   use mainio ! provides nsysi,nsyso,nsyse
   use endf   ! provides endf routines and variables
   use util   ! provides timer,error,openz,sigfig
   ! internals
   integer::nscr1,iprint,nendf,npend,noutp,nb,nw
   integer::n6,nx,nsub,matd,mf6mt5,i,idone,mfi,mti,mfd,mtd
   integer::nk,lsix,l203,l204,l205,l206,l207
   integer::ik,izap,law,ll,ne,ie,nmu,imu,itemp,mfb
   integer::izg,izr,idis,lr,ngas,j,nsec
   integer::n203,n204,n205,n206,n207,jg,ii,k,nold
   integer::ni,nm,mtb,ifini,np,istart,iend,ib
   integer::mpmin,mpmax,mdmin,mdmax,mtmin,mtmax,m3min,m3max,m4min,m4max
   integer::maxg
   real(kr)::time,za,awr,zain,thrg,en,enext,y
   real(kr)::y203,y204,y205,y206,y207,yyy
   real(kr)::a(10000)
   real(kr),dimension(:),allocatable::dic
   real(kr)::b(6)
   real(kr),dimension(:),allocatable::egas
   real(kr),dimension(:,:),allocatable::sgas
   ! IAEA, Oct 2026: MT875-891 used when MT16 is absent (has16), MF6
   ! yields of MT51-91 with LR=1 (mt6 list, pointers k2xx, m2xx),
   ! particle-unstable residuals (He-5, Li-5, B-8, B-9, H-4, Li-4,
   ! Be-6, B-7) (DLA, IAEA, Oct 2026)
   ! nsixmx 100000 -> 250000: MF6/MT5 with many product subsections
   ! (preprocessed MT201-207 evaluations, JENDL-5 In-115: storage
   ! exceeded in gas5y; 116210 words needed in NDLIB) (DLA, IAEA,
   ! 4-5 Nov 2026)
   integer,parameter::nsixmx=250000
   real(kr),dimension(:),allocatable::six
   integer::has16,nm6,mt6(2000),lsix5,lr1,m203,m204,m205,m206,m207
   integer::k203,k204,k205,k206,k207
   integer::mf6m18
   ! mf6/mt5 products and balance (IAEA, Oct 2026)
   ! np5mx 500 -> 1000 (356 MT5 products needed in NDLIB n) (DLA, IAEA,
   ! 5 Nov 2026)
   integer,parameter::np5mx=1000
   integer::mt5opt,np5,pz5(np5mx),pl5(np5mx),ios
   ! decay option and acer-equivalent mode (IAEA, Oct 2026)
   integer::idec,nm4,mt4(2000),fam(5),lmf6
   ! levels with break-up flags, messages (DLA, IAEA, 22 Dec 2026)
   integer::famlr(5),ifam,imsg
   integer::lofam(5),hifam(5)
   integer,parameter::izfam(5)=(/1001,1002,1003,2003,2004/)
   ! common grid option, repeated energies of mt1, yield tables that do
   ! not cover the reaction (DLA, IAEA, 25 Dec 2026)
   integer::ipass,nbp,ndep(5),nscr2,nou,nadd,iext,kext,nx1(5),nx2(5)
   integer::mg(5),nyl,nbs,ifnd,nnew
   integer,dimension(:),allocatable::kgas,kdo
   real(kr)::tolgr,edep,xk,xx1(5),xx2(5),yg(5),ethr
   real(kr),dimension(:),allocatable::bp,eadd
   real(kr),parameter::small=1.e-10_kr
   character(len=60)::strng
   character(len=160)::line
   real(kr)::dyr(5)
   real(kr),parameter::emax=1.e10_kr
   real(kr),parameter::zero=0
   real(kr),parameter::hund=100

   allocate(six(nsixmx))
   six=0 ! (DLA, IAEA, 5 Nov 2026)
   nscr1=10
   ! set iprint nonzero for gas production printout on listing
   iprint=0

   !--read user input
   call timer(time)
   write(nsyso,'(/'' gaspr...'',&
     &''add gas production cross sections'',&
     &27x,f8.1,''s'')') time
   write(nsyse,'(/'' gaspr...'',60x,f8.1,''s'')') time
   ! optional 4th and 5th parameters idec, mt5opt (DLA, IAEA, Oct 2026)
   idec=0
   mt5opt=0
   ! optional 6th parameter tolgr (DLA, IAEA, 25 Dec 2026)
   tolgr=0
   read(nsysi,'(a)') line
   read(line,*,iostat=ios) nendf,npend,noutp,idec,mt5opt,tolgr
   if (ios.ne.0) then
      tolgr=0
      idec=0
      mt5opt=0
      read(line,*,iostat=ios) nendf,npend,noutp,idec,mt5opt
   endif
   if (ios.ne.0) then
      idec=0
      mt5opt=0
      read(line,*,iostat=ios) nendf,npend,noutp,idec
      if (ios.ne.0) then
         idec=0
         read(line,*,iostat=ios) nendf,npend,noutp
         if (ios.ne.0) then
            backspace(nsysi)
            read(nsysi,*) nendf,npend,noutp
         endif
      endif
   endif
   if (idec.lt.0.or.idec.gt.3) call error('gaspr',&
     'idec must be 0, 1, 2 or 3',' ')
   if (mt5opt.lt.0.or.mt5opt.gt.2) call error('gaspr',&
     'mt5opt must be 0, 1 or 2',' ')
   if (tolgr.lt.zero.or.tolgr.gt.0.1e0_kr) call error('gaspr',&
     'illegal tolgr','0 (off) or the tolerance, at most 0.1')
   if (npend.lt.0) nscr1=-nscr1
   nscr2=11
   if (npend.lt.0) nscr2=-nscr2
   if (npend*noutp.lt.0) call error('gaspr',&
     'npend and noutp must both be binary',&
     'or both be coded')
   write(nsyso,'(/'' units:'',3i6)') nendf,npend,noutp
   ! idec and mt5opt echoed with the input; their meaning is printed
   ! after the input listing (DLA, IAEA, 13 Oct 2026)
   write(nsyso,'(&
     &'' residual decay option (idec) ......... '',i10/&
     &'' mf6/mt5 residual option (mt5opt) ..... '',i10/&
     &'' common grid tolerance (tolgr, 0 off) . '',f10.4)')&
     idec,mt5opt,tolgr
   select case (idec)
   case (0)
      strng='prompt break-up only'
   case (1)
      strng='prompt break-up + beta-delayed decays'
   case (2)
      strng='no residual decays'
   case default
      strng='acer-equivalent particle production'
   end select
   write(nsyso,'(/'' notes on the input options:''/&
     &''   idec='',i1,'': '',a)') idec,trim(strng)
   select case (mt5opt)
   case (0)
      strng='mt5 residuals never decayed (LANL)'
   case (1)
      strng='mt5 residuals decayed or not from the charge balance'
   case default
      strng='mt5 residuals always decayed'
   end select
   write(nsyso,'(''   mt5opt='',i1,'': '',a)') mt5opt,trim(strng)
   if (tolgr.gt.zero) write(nsyso,'(&
     &''   tolgr>0: nodes added so that mt203-207 are linearly''/&
     &''   interpolable within tolgr; all the sections of files 3,''/&
     &''   10, 13 and 23 on the common grid'')')
   call openz(nendf,0)
   call openz(npend,0)
   call openz(noutp,1)
   call openz(nscr1,1)
   if (tolgr.gt.zero) call openz(nscr2,1)

   !--check endf tape for mf6,mt5.
   !--also set flags for the absence or presence of charged-particle
   !--reactions and the endf version dependent partial cross section
   !--mt ranges.
   call repoz(nendf)
   call tpidio(nendf,0,0,a(1),nb,nw)
   call contio(nendf,0,0,a(1),nb,nw)
   za=c1h
   awr=c2h
   n6=n2h
   call contio(nendf,0,0,a(1),nb,nw)
   if (n1h.ne.0) then
      iverf=4
      nx=n6
   else if (n2h.eq.0) then
      iverf=5
   else
      iverf=6
   endif
   call skiprz(nendf,-1)
   if (iverf.ge.5) call contio(nendf,0,0,a(1),nb,nw)
   nsub=10
   zain=1
   if (iverf.ge.6) then
      call contio(nendf,0,0,a(1),nb,nw)
      nsub=n1h
      zain=int(nsub/10)
   endif
   call hdatio(nendf,0,0,a(1),nb,nw)
   matd=math
   do while (nb.ne.0)
      call moreio(nendf,0,0,a(1),nb,nw)
   enddo
   if (iverf.ne.4) nx=n2h
   ! the sections are read on the tape: the directory of mf1 is not
   ! reliable (DLA, IAEA, 31 Dec 2026)
   call secdic(nendf,matd,nx,6,dic,nw)
   if (nw.gt.size(a)) call error('gaspr',&
     'list of sections too long for the work array',' ')
   a(1:nw)=dic(1:nw)
   deallocate(dic)
   mf6mt5=0
   mf6m18=0
   nm6=0
   nm4=0
   fam=0
   i=1
   idone=0
   if (iverf .ge. 6) then
       mpmin=600
       mpmax=649
       mdmin=650
       mdmax=699
       mtmin=700
       mtmax=749
       m3min=750
       m3max=799
       m4min=800
       m4max=849
   else
       mpmin=700
       mpmax=718
       mdmin=720
       mdmax=738
       mtmin=740
       mtmax=758
       m3min=760
       m3max=768
       m4min=780
       m4max=798
   endif
   do while (i.le.nw.and.idone.eq.0)
      mfi=nint(a(1+i+1))
      mti=nint(a(1+i+2))
      if (mfi.gt.6) then
         idone=1
      else
         if (mfi.eq.6.and.mti.eq.5) mf6mt5=1
         if (mfi.eq.6.and.mti.eq.18) mf6m18=1
         if (mfi.eq.6.and.nm6.lt.2000) then
            nm6=nm6+1
            mt6(nm6)=mti
         endif
         ! file-4 reactions and mt600-849 level families (acer mode) (DLA, IAEA)
         if (mfi.eq.4.and.nm4.lt.2000) then
            nm4=nm4+1
            mt4(nm4)=mti
         endif
         if (mfi.eq.3) then
            if (mti.ge.mpmin.and.mti.le.mpmax) fam(1)=1
            if (mti.ge.mdmin.and.mti.le.mdmax) fam(2)=1
            if (mti.ge.mtmin.and.mti.le.mtmax) fam(3)=1
            if (mti.ge.m3min.and.mti.le.m3max) fam(4)=1
            if (mti.ge.m4min.and.mti.le.m4max) fam(5)=1
         endif
         i=i+6
      endif
   enddo
   call repoz(nendf)
   l203=0
   l204=0
   l205=0
   l206=0
   l207=0
   nsum=0
   ncomp=0
   if (mf6mt5.ne.0) then
      write(nsyso,'(/'' mf6,mt5 found'')')
      mfd=6
      mtd=5
      call findf(matd,mfd,mtd,nendf)
      call contio(nendf,0,0,a(1),nb,nw)
      nk=n1h
      lsix=1
      l203=0
      l204=0
      l205=0
      l206=0
      l207=0
      np5=0
      do ik=1,nk
         ! the yield is read directly into six: a(10000) overflowed
         ! with long yield tables (DLA, IAEA, 22 Dec 2026)
         if (lsix+2*npage+1000.gt.nsixmx)&
           call error('gaspr','storage for mf6/mt5 yields exceeded',&
             'increase nsixmx')
         call tab1io(nendf,0,0,six(lsix),nb,nw)
         izap=nint(c1h)
         law=l2h
         ll=lsix+nw
         do while (nb.ne.0)
            if (ll+npage.gt.nsixmx)&
              call error('gaspr','storage for mf6/mt5 yields exceeded',&
                'increase nsixmx')
            call moreio(nendf,0,0,six(ll),nb,nw)
            ll=ll+nw
         enddo
         nw=ll-lsix
         ! keep the yields of all products except photons and
         ! electrons (balance check and residual decay) (DLA, IAEA)
         if (izap.gt.0.and.izap.ne.11) then
            if (np5.ge.np5mx)&
              call error('gaspr','too many mf6/mt5 products',&
                'increase np5mx')
            np5=np5+1
            pz5(np5)=izap
            pl5(np5)=lsix
            lsix=lsix+nw
         endif
         if (law.eq.6) then
            call contio(nendf,0,0,a,nb,nw)
         else if (law.eq.1.or.law.eq.2.or.law.eq.5) then
            call tab2io(nendf,0,0,a,nb,nw)
            ne=n2h
            do ie=1,ne
               call listio(nendf,0,0,a,nb,nw)
               do while (nb.ne.0)
                  call moreio(nendf,0,0,a,nb,nw)
               enddo
            enddo
         else if (law.eq.7) then
            call tab2io(nendf,0,0,a,nb,nw)
            ne=n2h
            do ie=1,ne
               call tab2io(nendf,0,0,a,nb,nw)
               nmu=n2h
               do imu=1,nmu
                  call tab1io(nendf,0,0,a,nb,nw)
                  do while (nb.ne.0)
                     call moreio(nendf,0,0,a,nb,nw)
                  enddo
               enddo
            enddo
         endif
      enddo
   endif

   !--mt5: charge/mass balance, decay of the unstable residuals and
   !--total yield tables of p, d, t, He-3 and He-4 (DLA, IAEA, Oct 2026)
   if (mf6mt5.ne.0) call gas5y(six,lsix,nsixmx,np5,pz5,pl5,za,zain,&
     idec,mt5opt,l203,l204,l205,l206,l207)

   lsix5=1
   if (mf6mt5.ne.0) lsix5=lsix

   !--loop over all temperatures on the pendf tape
   call repoz(npend)
   call repoz(noutp)
   call tpidio(npend,noutp,0,a(1),nb,nw)
   itemp=0
  225 continue
   itemp=itemp+1
   call contio(npend,0,0,b(1),nb,nw)
   if (mfh.eq.0) go to 550

   !--copy data through file3, include any partial
   !-charged-particle cross sections.
   call repoz(nscr1)
   call contio(0,nscr1,0,b(1),nb,nw)
   call tofend(npend,nscr1,0,a(1))
   call tofend(npend,nscr1,0,a(1))
   idone=0
   do while (idone.eq.0)
      call contio(npend,0,0,b(1),nb,nw)
      mfb=mfh
      mtb=mth
      ! copy up to mt891: (n,2n) levels are used when mt16 is absent
      ! (DLA, IAEA, Oct 2026)
      if (mth.gt.891.or.mth.eq.0) then
         idone=1
      else
         call contio(0,nscr1,0,b(1),nb,nw)
         call tosend(npend,nscr1,0,a(1))
      endif
   enddo
   call contio(0,nscr1,0,b(1),nb,nw)

   !--reposition npend to the location where gas production
   !--cross sections would go.
   call repoz(npend)
   call tpidio(npend,0,0,a(1),nb,nw)
   if (itemp.gt.1) then
      do i=2,itemp
         call tomend(npend,0,0,a(1))
      enddo
   endif
   call tofend(npend,0,0,a(1))
   call tofend(npend,0,0,a(1))
   idone=0
   do while (idone.eq.0)
      call contio(npend,0,0,b(1),nb,nw)
      if (mth.gt.200.or.mth.eq.0) then
         idone=1
      else
         call tosend(npend,0,0,a(1))
      endif
   enddo

   !--families of levels mt600-849 with a break-up flag (lr=1 or 22-36):
   !--their levels are used instead of mt103-107 (DLA, IAEA, 22 Dec 2026)
   lofam(1)=mpmin
   hifam(1)=mpmax
   lofam(2)=mdmin
   hifam(2)=mdmax
   lofam(3)=mtmin
   hifam(3)=mtmax
   lofam(4)=m3min
   hifam(4)=m3max
   lofam(5)=m4min
   hifam(5)=m4max
   famlr=0
   if (idec.le.2) then
      call repoz(nscr1)
      call tofend(nscr1,0,0,a(1))
      call tofend(nscr1,0,0,a(1))
      idone=0
      do while (idone.eq.0)
         call contio(nscr1,0,0,a(1),nb,nw)
         if (mth.eq.0.or.mth.gt.m4max) then
            idone=1
         else
            ifam=0
            do i=1,5
               if (mth.ge.lofam(i).and.mth.le.hifam(i)) ifam=i
            enddo
            if (ifam.gt.0) then
               en=0
               call gety1(en,enext,idis,y,nscr1,a(1))
               lr=l2h
               if (lr.eq.1.or.(lr.ge.22.and.lr.le.36)) famlr(ifam)=1
            endif
            call tosend(nscr1,0,0,a(1))
         endif
      enddo
      if (itemp.eq.1) then
         do i=1,5
            if (famlr(i).eq.1) write(nsyso,'(/'' levels mt'',i3,''-'',&
              &i3,'' with break-up flags (lr): used instead of mt'',i3)')&
              lofam(i),hifam(i),102+i
         enddo
      endif
   endif

   !--check the reactions in file 3 for gas threshold
   call repoz(nscr1)
   call tofend(nscr1,0,0,a(1))
   call tofend(nscr1,0,0,a(1))
   thrg=emax
   has16=0
  240 continue
   call contio(nscr1,0,0,a(1),nb,nw)
   if (mth.eq.16) has16=1
   if (mth.gt.200.and.mth.lt.mpmin) go to 245
   if (mth.eq.0.or.mth.gt.891) go to 250
   if (mth.gt.m4max.and.mth.lt.875) go to 245
   if (mth.ge.875.and.has16.eq.1) go to 245
   izg=0
   izr=nint(za+zain)
   en=0
   call gety1(en,enext,idis,y,nscr1,a(1))
   lr=l2h
   ! acer-equivalent mode (DLA, IAEA, Oct 2026)
   if (idec.eq.3) then
      call acrsel(mth,nint(za),nint(zain),nm6,mt6,nm4,mt4,fam,&
        mpmin,mpmax,mdmin,mdmax,mtmin,mtmax,m3min,m3max,m4min,m4max,&
        mf6mt5,lmf6,dyr)
      if (lmf6.ge.0) then
         if (lmf6.ge.1.or.sum(dyr).gt.zero) then
            if (enext.lt.thrg) thrg=enext
         endif
      endif
      go to 245
   endif
   if (mth.ge.1.and.mth.le.4) go to 245
   if (mth.eq.5.and.mf6mt5.eq.1) izg=1
   if (mth.ge.6.and.mth.le.10) go to 245
   if (mth.eq.11) izg=1
   if (mth.eq.11) izr=izr-1004
   if (mth.ge.12.and.mth.le.15) go to 245
   if (mth.eq.16) izr=izr-2
   if (mth.eq.17) izr=izr-3
   ! light charged particles in mf6/mt18 (only the total fission is
   ! checked; mt19-21 and mt38 are partials of mt18) (DLA, IAEA, Oct 2026)
   if (mth.eq.18.and.mf6m18.eq.1) then
      call gas6y(nendf,matd,mth,six,lsix5,nsixmx,&
        k203,k204,k205,k206,k207,0)
      if (k203+k204+k205+k206+k207.gt.0) then
         if (enext.lt.thrg) thrg=enext
      endif
      go to 245
   endif
   if (mth.ge.18.and.mth.le.21) go to 245
   if (mth.ge.22.and.mth.le.25) izg=1
   if (mth.eq.22) izr=izr-2005
   if (mth.eq.23) izr=izr-6013
   if (mth.eq.24) izr=izr-2006
   if (mth.eq.25) izr=izr-2007
   if (mth.ge.26.and.mth.le.27) go to 245
   if (mth.ge.28.and.mth.le.32) izg=1
   if (mth.eq.28) izr=izr-1002
   if (mth.eq.29) izr=izr-4009
   if (mth.eq.30) izr=izr-4010
   if (mth.eq.31) go to 245
   if (mth.ge.32.and.mth.le.36) izg=1
   if (mth.eq.32) izr=izr-1003
   if (mth.eq.33) izr=izr-1004
   if (mth.eq.34) izr=izr-2004
   if (mth.eq.35) izr=izr-5011
   if (mth.eq.36) izr=izr-5012
   if (mth.eq.37) izr=izr-4
   if (mth.ge.38.and.mth.le.40) go to 245
   if (mth.ge.41.and.mth.le.42) izg=1
   if (mth.eq.41) izr=izr-1003
   if (mth.eq.42) izr=izr-1004
   if (mth.eq.43) go to 245
   if (mth.ge.44.and.mth.le.45) izg=1
   if (mth.eq.44) izr=izr-2003
   if (mth.eq.45) izr=izr-3006
   if (mth.ge.46.and.mth.le.50) go to 245
   if (mth.ge.51.and.mth.le.91) then
      izr=izr-1
      if (lr.ge.22.and.lr.le.25) izg=1
      if (lr.eq.22) izr=izr-2004
      if (lr.eq.23) izr=izr-6012
      if (lr.eq.24) izr=izr-2005
      if (lr.eq.25) izr=izr-2006
      if (lr.ge.28.and.lr.le.30) izg=1
      if (lr.eq.28) izr=izr-1001
      if (lr.eq.29) izr=izr-4008
      if (lr.eq.30) izr=izr-4009
      if (lr.ge.32.and.lr.le.36) izg=1
      if (lr.eq.32) izr=izr-1002
      if (lr.eq.33) izr=izr-1003
      if (lr.eq.34) izr=izr-2003
      if (lr.eq.35) izr=izr-5010
      if (lr.eq.36) izr=izr-5011
      ! breakup particles given in mf6 (DLA, IAEA, Oct 2026)
      if (lr.eq.1) izg=1
   endif
   if (mth.ge.92.and.mth.le.101) go to 245
   if (mth.ge.103.and.mth.le.117) izg=1
   if (mth.eq.103) izr=izr-1001
   if (mth.eq.104) izr=izr-1002
   if (mth.eq.105) izr=izr-1003
   if (mth.eq.106) izr=izr-2003
   if (mth.eq.107) izr=izr-2004
   !--always skip levels for mt103-107, except the levels of a family
   !--with break-up flags (DLA, IAEA, 22 Dec 2026)
   ifam=0
   do i=1,5
      if (mth.ge.lofam(i).and.mth.le.hifam(i)) ifam=i
   enddo
   if (ifam.gt.0) then
      if (famlr(ifam).eq.0) go to 245
      izg=1
   endif
   if (mth.eq.108) izr=izr-4008
   if (mth.eq.109) izr=izr-6012
   if (mth.eq.111) izr=izr-2002
   if (mth.eq.112) izr=izr-3005
   if (mth.eq.113) izr=izr-5011
   if (mth.eq.114) izr=izr-5010
   if (mth.eq.115) izr=izr-2003
   if (mth.eq.116) izr=izr-2004
   if (mth.eq.117) izr=izr-3006
   if (mth.ge.154.and.mth.le.159) izg=1
   if (mth.ge.162.and.mth.le.200) izg=1
   if (mth.eq.152) izr=izr-5
   if (mth.eq.153) izr=izr-6
   if (mth.eq.154) izr=izr-1005
   if (mth.eq.155) izr=izr-3007
   if (mth.eq.156) izr=izr-1005
   if (mth.eq.157) izr=izr-1005
   if (mth.eq.158) izr=izr-3007
   if (mth.eq.159) izr=izr-3007
   if (mth.eq.160) izr=izr-7
   if (mth.eq.161) izr=izr-8
   if (mth.eq.162) izr=izr-1006
   if (mth.eq.163) izr=izr-1007
   if (mth.eq.164) izr=izr-1008
   if (mth.eq.165) izr=izr-2008
   if (mth.eq.166) izr=izr-2009
   if (mth.eq.167) izr=izr-2010
   if (mth.eq.168) izr=izr-2011
   if (mth.eq.169) izr=izr-1006
   if (mth.eq.170) izr=izr-1007
   if (mth.eq.171) izr=izr-1008
   if (mth.eq.172) izr=izr-1006
   if (mth.eq.173) izr=izr-1007
   if (mth.eq.174) izr=izr-1008
   if (mth.eq.175) izr=izr-1009
   if (mth.eq.176) izr=izr-2005
   if (mth.eq.177) izr=izr-2006
   if (mth.eq.178) izr=izr-2007
   if (mth.eq.179) izr=izr-2005
   if (mth.eq.180) izr=izr-4011
   if (mth.eq.181) izr=izr-3008
   if (mth.eq.182) izr=izr-2005
   if (mth.eq.183) izr=izr-2004
   if (mth.eq.184) izr=izr-2005
   if (mth.eq.185) izr=izr-2006
   if (mth.eq.186) izr=izr-3005
   if (mth.eq.187) izr=izr-3006
   if (mth.eq.188) izr=izr-3007
   if (mth.eq.189) izr=izr-3008
   if (mth.eq.190) izr=izr-2004
   if (mth.eq.191) izr=izr-3004
   if (mth.eq.192) izr=izr-3005
   if (mth.eq.193) izr=izr-4007
   if (mth.eq.194) izr=izr-2006
   if (mth.eq.195) izr=izr-4012
   if (mth.eq.196) izr=izr-3009
   if (mth.eq.197) izr=izr-3003
   if (mth.eq.198) izr=izr-3004
   if (mth.eq.199) izr=izr-4009
   if (mth.eq.200) izr=izr-2007
   ! (n,2n) given only by levels (DLA, IAEA, Oct 2026)
   if (mth.ge.875.and.mth.le.891) izr=izr-2
   ! particle-unstable residuals (not for mt5, where izr is the
   ! compound nucleus) (IAEA, Oct 2026)
   if (mth.ne.5) then
      call decgas(izr,dyr,ii,idec)
      if (ii.eq.1) izg=1
   endif
   if (izg.eq.0.and.&
     (izr.gt.2004.or.izr.le.0)) go to 245
   if (enext.lt.thrg) thrg=enext
  245 continue
   call tosend(nscr1,0,0,a(1))
   go to 240
  250 continue
   if (itemp.eq.1)&
      write(nsyso,'(/'' the gas production threshold is'',&
      &1pe12.4,'' ev'')') thrg

   !--read through the scratch tape
   !--collecting gas production in the process
   !--use the energy grid of mt1 starting at thrg
   call repoz(nscr1)
   call tofend(nscr1,0,0,a(1))
   call tofend(nscr1,0,0,a(1))
   call contio(nscr1,0,0,a(1),nb,nw)
   en=0
   call gety1(en,enext,idis,y,nscr1,a(1))
   maxg=nint(a(6))
    if (allocated(egas)) then
       deallocate(egas)
       deallocate(sgas)
    endif
   if (allocated(kgas)) deallocate(kgas)
   if (allocated(kdo)) deallocate(kdo)
   allocate (egas(maxg))
   allocate (sgas(5,maxg))
   allocate (kgas(maxg))
   allocate (kdo(maxg))
   kgas=0
   kdo=1
   enext=thrg
   i=0
   do while (enext.lt.emax)
      i=i+1
      if (i.gt.maxg) call error('gaspr',&
        'too many gas production energy points',' ')
      en=enext
      call gety1(en,enext,idis,y,nscr1,a(1))
      egas(i)=en
      ! the next energy is repeated on the tape (a step): it is taken
      ! twice, first with the values of its lower side (kgas=4); it
      ! was taken once, with the values of the upper side (DLA, IAEA,
      ! 25 Dec 2026)
      if (idis.eq.1.and.enext.lt.emax) then
         i=i+1
         if (i.gt.maxg) call error('gaspr',&
           'too many gas production energy points',' ')
         egas(i)=enext
         kgas(i)=4
      endif
   enddo
   ngas=i
   ! a gas threshold taken from a partial section can be a rounding
   ! unit below the first mt1 point: both were written, equal on the
   ! tape (DLA, IAEA, 22 Dec 2026)
   if (ngas.ge.2) then
      if (egas(2)-egas(1).le.small*egas(2).and.kgas(2).eq.0) then
         do i=2,ngas-1
            egas(i)=egas(i+1)
            kgas(i)=kgas(i+1)
         enddo
         ngas=ngas-1
      endif
   endif
   if (itemp.eq.1) write(nsyso,'(/'' found'',i6,'' points'')') ngas
   call tosend(nscr1,0,0,a(1))
   if (itemp.eq.1) write(nsyso,&
     '(/'' pendf mt  mt203  mt204  mt205  mt206  mt207''/&
     &'' ________  _____  _____  _____  _____  _____'')')
   do i=1,ngas
      do j=1,5
         sgas(j,i)=0
      enddo
   enddo
   has16=0
   ! messages on the yield tables for the first temperature only
   ! (DLA, IAEA, 22 Dec 2026)
   imsg=0
   if (itemp.eq.1) imsg=1
   ! passes of the common grid option (DLA, IAEA, 25 Dec 2026)
   ipass=1
   nbp=0
   ndep=0
   edep=emax

   !--loop over other reactions and
   !--sum up gas production values
  270 continue
   call contio(nscr1,0,0,a(1),nb,nw)
   if (mth.eq.16) has16=1
   iext=0
   ! acer-equivalent mode (DLA, IAEA, Oct 2026)
   if (idec.eq.3) then
      if (mth.eq.0.or.mth.gt.891) go to 330
      call acrsel(mth,nint(za),nint(zain),nm6,mt6,nm4,mt4,fam,&
        mpmin,mpmax,mdmin,mdmax,mtmin,mtmax,m3min,m3max,m4min,m4max,&
        mf6mt5,lmf6,dyr)
      if (lmf6.lt.0) go to 310
      en=0
      call gety1(en,enext,idis,y,nscr1,a(1))
      y203=dyr(1)
      y204=dyr(2)
      y205=dyr(3)
      y206=dyr(4)
      y207=dyr(5)
      m203=l203
      m204=l204
      m205=l205
      m206=l206
      m207=l207
      if (lmf6.eq.2) then
         ! mt5: mf6 yields (residuals not decayed for idec=3) (DLA, IAEA)
         if (l203.gt.0) y203=111
         if (l204.gt.0) y204=111
         if (l205.gt.0) y205=111
         if (l206.gt.0) y206=111
         if (l207.gt.0) y207=111
      else if (lmf6.eq.1) then
         ! particles tabulated in file 6
         call gas6y(nendf,matd,mth,six,lsix5,nsixmx,&
           k203,k204,k205,k206,k207,imsg)
         ! exclusive reaction (not fission): the yields hold outside
         ! their tables, as in acer (DLA, IAEA, 25 Dec 2026)
         if (mth.ne.38.and.(mth.lt.18.or.mth.gt.21)) iext=1
         if (k203.gt.0) y203=111
         if (k204.gt.0) y204=111
         if (k205.gt.0) y205=111
         if (k206.gt.0) y206=111
         if (k207.gt.0) y207=111
         m203=k203
         m204=k204
         m205=k205
         m206=k206
         m207=k207
      endif
      go to 305
   endif
   if (mth.gt.200.and.mth.lt.mpmin) go to 310
   if (mth.eq.0.or.mth.gt.891) go to 330
   if (mth.gt.m4max.and.mth.lt.875) go to 310
   if (mth.ge.875.and.has16.eq.1) go to 310
   if (mth.le.4) go to 310
   if (mth.ge.6.and.mth.le.10) go to 310
   if (mth.ge.12.and.mth.le.15) go to 310
   ! light charged particles in mf6/mt18 (DLA, IAEA, Oct 2026)
   if (mth.eq.18.and.mf6m18.eq.1) then
      call gas6y(nendf,matd,mth,six,lsix5,nsixmx,&
        k203,k204,k205,k206,k207,imsg)
      if (k203+k204+k205+k206+k207.eq.0) go to 310
      en=0
      call gety1(en,enext,idis,y,nscr1,a(1))
      y203=0
      y204=0
      y205=0
      y206=0
      y207=0
      strng=' '
      if (k203.gt.0) y203=111
      if (k204.gt.0) y204=111
      if (k205.gt.0) y205=111
      if (k206.gt.0) y206=111
      if (k207.gt.0) y207=111
      if (k203.gt.0) strng=trim(strng)//' p'
      if (k204.gt.0) strng=trim(strng)//' d'
      if (k205.gt.0) strng=trim(strng)//' t'
      if (k206.gt.0) strng=trim(strng)//' he3'
      if (k207.gt.0) strng=trim(strng)//' he4'
      m203=k203
      m204=k204
      m205=k205
      m206=k206
      m207=k207
      if (itemp.eq.1.and.ipass.eq.1) call mess('gaspr',&
        'light charged particles given in mf6/mt18:'//trim(strng),&
        'counted (unusual evaluations; mt19-21,38 not used)')
      go to 305
   endif
   if (mth.ge.18.and.mth.le.21) go to 310
   if (mth.ge.38.and.mth.le.40) go to 310
   if (mth.eq.43) go to 310
   if (mth.ge.46.and.mth.le.50) go to 310
   if (mth.ge.92.and.mth.le.101) go to 310
   !--always skip levels for mt103-107, except the levels of a family
   !--with break-up flags, used instead of mt103-107 (DLA, IAEA,
   !--22 Dec 2026)
   ifam=0
   do i=1,5
      if (mth.ge.lofam(i).and.mth.le.hifam(i)) ifam=i
   enddo
   if (ifam.gt.0) then
      if (famlr(ifam).eq.0) go to 310
   endif
   if (mth.ge.103.and.mth.le.107) then
      if (famlr(mth-102).eq.1) go to 310
   endif
   if (mth.eq.152.or.mth.eq.153.or.mth.eq.160.or.mth.eq.161)go to 310
   en=0
   call gety1(en,enext,idis,y,nscr1,a(1))
   lr=l2h
   izr=nint(za+zain)
   y203=0
   y204=0
   y205=0
   y206=0
   y207=0
   lr1=0
   m203=l203
   m204=l204
   m205=l205
   m206=l206
   m207=l207
   if (mth.eq.5.and.mf6mt5.eq.1) then
      if (l203.gt.0) y203=111
      if (l204.gt.0) y204=111
      if (l205.gt.0) y205=111
      if (l206.gt.0) y206=111
      if (l207.gt.0) y207=111
   else if (mth.eq.11) then
      izr=izr-1004
      y204=1
   else if (mth.eq.16) then
      izr=izr-2
   else if (mth.eq.17) then
      izr=izr-3
   else if (mth.eq.22) then
      izr=izr-2005
      y207=1
   else if (mth.eq.23) then
      izr=izr-6013
      y207=3
   else if (mth.eq.24) then
      izr=izr-2006
      y207=1
   else if (mth.eq.25) then
      izr=izr-2007
      y207=1
   else if (mth.eq.28) then
      izr=izr-1002
      y203=1
   else if (mth.eq.29) then
      izr=izr-4009
      y207=2
   else if (mth.eq.30) then
      izr=izr-4010
      y207=2
   else if (mth.eq.32) then
      izr=izr-1003
      y204=1
   else if (mth.eq.33) then
      izr=izr-1004
      y205=1
   else if (mth.eq.34) then
      izr=izr-2004
      y206=1
   else if (mth.eq.35) then
      izr=izr-5011
      y204=1
      y207=2
   else if (mth.eq.36) then
      izr=izr-5012
      y205=1
      y207=2
   else if (mth.eq.37) then
      izr=izr-4
   else if (mth.eq.41) then
      izr=izr-1003
      y203=1
   else if (mth.eq.42) then
      izr=izr-1004
      y203=1
   else if (mth.eq.44) then
      izr=izr-2003
      y203=2
   else if (mth.eq.45) then
      izr=izr-3006
      y203=1
      y207=1
   else if (mth.ge.51.and.mth.le.91) then
      izr=izr-1
      if (lr.eq.22) then
         izr=izr-2004
         y207=1
      else if (lr.eq.23) then
         izr=izr-6012
         y207=3
      else if (lr.eq.24) then
         izr=izr-2005
         y207=1
      else if (lr.eq.25) then
         izr=izr-2006
         y207=1
      else if (lr.eq.28) then
         izr=izr-1001
         y203=1
      else if (lr.eq.29) then
         izr=izr-4008
         y207=2
      else if (lr.eq.30) then
         izr=izr-4009
         y207=2
      else if (lr.eq.32) then
         izr=izr-1002
         y204=1
      else if (lr.eq.33) then
         izr=izr-1003
         y205=1
      else if (lr.eq.34) then
         izr=izr-2003
         y206=1
      else if (lr.eq.35) then
         izr=izr-5010
         y204=1
         y207=2
      else if (lr.eq.36) then
         izr=izr-5011
         y205=1
         y207=2
      else if (lr.eq.39) then
         izr=izr
      else if (lr.eq.40) then
         izr=izr
      else if (lr.eq.1) then
         ! breakup particles given in mf6: use their yields if the
         ! section exists, otherwise only the neutron (DLA, IAEA, Oct 2026)
         do ii=1,nm6
            if (mt6(ii).eq.mth) lr1=1
         enddo
         if (lr1.eq.1) then
            call gas6y(nendf,matd,mth,six,lsix5,nsixmx,&
              k203,k204,k205,k206,k207,imsg)
            iext=1
            if (k203.gt.0) y203=111
            if (k204.gt.0) y204=111
            if (k205.gt.0) y205=111
            if (k206.gt.0) y206=111
            if (k207.gt.0) y207=111
            m203=k203
            m204=k204
            m205=k205
            m206=k206
            m207=k207
         endif
      endif
   else if (mth.eq.103) then
      izr=izr-1001
      y203=1
   else if (mth.eq.104) then
      izr=izr-1002
      y204=1
   else if (mth.eq.105) then
      izr=izr-1003
      y205=1
   else if (mth.eq.106) then
      izr=izr-2003
      y206=1
   else if (mth.eq.107) then
      izr=izr-2004
      y207=1
   else if (mth.eq.108) then
      izr=izr-4008
      y207=2
   else if (mth.eq.109) then
      izr=izr-6012
      y207=3
   else if (mth.eq.111) then
      izr=izr-2002
      y203=2
   else if (mth.eq.112) then
      izr=izr-3005
      y203=1
      y207=1
   else if (mth.eq.113) then
      izr=izr-5011
      y205=1
      y207=2
   else if (mth.eq.114) then
      izr=izr-5010
      y204=1
      y207=2
   else if (mth.eq.115) then
      izr=izr-2003
      y203=1
      y204=1
   else if (mth.eq.116) then
      izr=izr-2004
      y203=1
      y205=1
   else if (mth.eq.117) then
      izr=izr-3006
      y204=1
      y207=1
   else if (mth.eq.152) then
      izr=izr-5
   else if (mth.eq.153) then
      izr=izr-6
   else if (mth.eq.154) then
      izr=izr-1005
      y205=1
   else if (mth.eq.155) then
      izr=izr-3007
      y205=1
      y207=1
   else if (mth.eq.156) then
      izr=izr-1005
      y203=1
   else if (mth.eq.157) then
      izr=izr-1005
      y204=1
   else if (mth.eq.158) then
      izr=izr-3007
      y204=1
      y207=1
   else if (mth.eq.159) then
      izr=izr-3007
      y203=1
      y207=1
   else if (mth.eq.160) then
      izr=izr-7
   else if (mth.eq.161) then
      izr=izr-8
   else if (mth.eq.162) then
      izr=izr-1006
      y203=1
   else if (mth.eq.163) then
      izr=izr-1007
      y203=1
   else if (mth.eq.164) then
      izr=izr-1008
      y203=1
   else if (mth.eq.165) then
      izr=izr-2008
      y207=1
   else if (mth.eq.166) then
      izr=izr-2009
      y207=1
   else if (mth.eq.167) then
      izr=izr-2010
      y207=1
   else if (mth.eq.168) then
      izr=izr-2011
      y207=1
   else if (mth.eq.169) then
      izr=izr-1006
      y204=1
   else if (mth.eq.170) then
      izr=izr-1007
      y204=1
   else if (mth.eq.171) then
      izr=izr-1008
      y204=1
   else if (mth.eq.172) then
      izr=izr-1006
      y205=1
   else if (mth.eq.173) then
      izr=izr-1007
      y205=1
   else if (mth.eq.174) then
      izr=izr-1008
      y205=1
   else if (mth.eq.175) then
      izr=izr-1009
      y205=1
   else if (mth.eq.176) then
      izr=izr-2005
      y206=1
   else if (mth.eq.177) then
      izr=izr-2006
      y206=1
   else if (mth.eq.178) then
      izr=izr-2007
      y206=1
   else if (mth.eq.179) then
      izr=izr-2005
      y203=2
   else if (mth.eq.180) then
      izr=izr-4011
      y207=2
   else if (mth.eq.181) then
      izr=izr-3008
      y203=1
      y207=1
   else if (mth.eq.182) then
      izr=izr-2005
      y204=1
      y205=1
   else if (mth.eq.183) then
      izr=izr-2004
      y203=1
      y204=1
   else if (mth.eq.184) then
      izr=izr-2005
      y203=1
      y205=1
   else if (mth.eq.185) then
      izr=izr-2006
      y204=1
      y205=1
   else if (mth.eq.186) then
      izr=izr-3005
      y203=1
      y206=1
   else if (mth.eq.187) then
      izr=izr-3006
      y204=1
      y206=1
   else if (mth.eq.188) then
      izr=izr-3007
      y205=1
      y206=1
   else if (mth.eq.189) then
      izr=izr-3008
      y205=1
      y207=1
   else if (mth.eq.190) then
      izr=izr-2004
      y203=2
   else if (mth.eq.191) then
      izr=izr-3004
      y203=1
      y206=1
   else if (mth.eq.192) then
      izr=izr-3005
      y204=1
      y206=1
   else if (mth.eq.193) then
      izr=izr-4007
      y206=1
      y207=1
   else if (mth.eq.194) then
      izr=izr-2006
      y203=2
   else if (mth.eq.195) then
      izr=izr-4012
      y207=2
   else if (mth.eq.196) then
      izr=izr-3009
      y203=1
      y207=1
   else if (mth.eq.197) then
      izr=izr-3003
      y203=3
   else if (mth.eq.198) then
      izr=izr-3004
      y203=3
   else if (mth.eq.199) then
      izr=izr-4009
      y203=2
      y207=1
   else if (mth.eq.200) then
      izr=izr-2007
      y203=2
   else if (mth.ge.875.and.mth.le.891) then
      ! (n,2n) given only by levels (DLA, IAEA, Oct 2026)
      izr=izr-2
   else if (ifam.gt.0) then
      ! level of a family with break-up flags: the emitted particle,
      ! the break-up particles of lr and the residual (DLA, IAEA,
      ! 22 Dec 2026)
      izr=izr-izfam(ifam)
      if (ifam.eq.1) y203=1
      if (ifam.eq.2) y204=1
      if (ifam.eq.3) y205=1
      if (ifam.eq.4) y206=1
      if (ifam.eq.5) y207=1
      if (lr.eq.22) then
         izr=izr-2004
         y207=y207+1
      else if (lr.eq.23) then
         izr=izr-6012
         y207=y207+3
      else if (lr.eq.24) then
         izr=izr-2005
         y207=y207+1
      else if (lr.eq.25) then
         izr=izr-2006
         y207=y207+1
      else if (lr.eq.28) then
         izr=izr-1001
         y203=y203+1
      else if (lr.eq.29) then
         izr=izr-4008
         y207=y207+2
      else if (lr.eq.30) then
         izr=izr-4009
         y207=y207+2
      else if (lr.eq.32) then
         izr=izr-1002
         y204=y204+1
      else if (lr.eq.33) then
         izr=izr-1003
         y205=y205+1
      else if (lr.eq.34) then
         izr=izr-2003
         y206=y206+1
      else if (lr.eq.35) then
         izr=izr-5010
         y204=y204+1
         y207=y207+2
      else if (lr.eq.36) then
         izr=izr-5011
         y205=y205+1
         y207=y207+2
      else if (lr.eq.1) then
         ! all the products given in mf6 (the emitted particle too):
         ! their yields, no residual decay
         do ii=1,nm6
            if (mt6(ii).eq.mth) lr1=1
         enddo
         if (lr1.eq.1) then
            call gas6y(nendf,matd,mth,six,lsix5,nsixmx,&
              k203,k204,k205,k206,k207,imsg)
            iext=1
            y203=0
            y204=0
            y205=0
            y206=0
            y207=0
            if (k203.gt.0) y203=111
            if (k204.gt.0) y204=111
            if (k205.gt.0) y205=111
            if (k206.gt.0) y206=111
            if (k207.gt.0) y207=111
            m203=k203
            m204=k204
            m205=k205
            m206=k206
            m207=k207
            izr=0
         endif
      endif
   endif
   ! light or particle-unstable residuals (not for mt5, where izr is
   ! the compound nucleus and the residuals are in mf6) (IAEA, Oct 2026)
   if (mth.ne.5) then
      if (izr.eq.1001) y203=y203+1
      if (izr.eq.1002) y204=y204+1
      if (izr.eq.1003) y205=y205+1
      if (izr.eq.2003) y206=y206+1
      if (izr.eq.2004) y207=y207+1
      call decgas(izr,dyr,ii,idec)
      if (ii.eq.1) then
         y203=y203+dyr(1)
         y204=y204+dyr(2)
         y205=y205+dyr(3)
         y206=y206+dyr(4)
         y207=y207+dyr(5)
      endif
   endif
  305 continue
   if (y203.eq.zero.and.y204.eq.zero.and.y205.eq.zero&
     .and.y206.eq.zero.and.y207.eq.zero) go to 310
   enext=thrg
   if (itemp.eq.1.and.ipass.eq.1)&
     write(nsyso,'(i8,5(4x,f3.1))') mth,y203,y204,y205,y206,y207
   yg(1)=y203
   yg(2)=y204
   yg(3)=y205
   yg(4)=y206
   yg(5)=y207
   mg(1)=m203
   mg(2)=m204
   mg(3)=m205
   mg(4)=m206
   mg(5)=m207
   nx1=0
   nx2=0
   ifnd=0
   ethr=egas(1)
   i=0
   do while (i.lt.ngas)
      i=i+1
      ! second and third passes of the common grid: only the new nodes
      if (kdo(i).eq.0) cycle
      en=egas(i)
      ! lower side of a repeated energy of mt1 (DLA, IAEA, 25 Dec 2026)
      if (kgas(i).eq.4) then
         en=egas(i)*(1-small)
         if (i.gt.1) then
            if (en.le.egas(i-1)) en=egas(i)
         endif
      endif
      call gety1(en,enext,idis,y,nscr1,a(1))
      ! last node where the cross section of the reaction is still zero
      if (ifnd.eq.0) then
         if (y.ne.zero) then
            ifnd=1
         else
            ethr=egas(i)
         endif
      endif
      do j=1,5
         if (yg(j).gt.hund) then
            yyy=gyld(six,mg(j),en,iext,kext,xk)
            sgas(j,i)=sgas(j,i)+yyy*y
            if (kext.eq.1.and.y.ne.zero) then
               nx1(j)=nx1(j)+1
               xx1(j)=xk
            else if (kext.eq.2.and.y.ne.zero) then
               nx2(j)=nx2(j)+1
               xx2(j)=xk
            endif
         else
            sgas(j,i)=sgas(j,i)+yg(j)*y
         endif
      enddo
   enddo
   ! candidate nodes of the common grid: the energies of the yield
   ! tables above the last node where the cross section of the
   ! reaction is zero (DLA, IAEA, 25 Dec 2026)
   if (tolgr.gt.zero.and.ipass.eq.1.and.ifnd.eq.1) then
      do j=1,5
         if (yg(j).gt.hund) then
            ndep(j)=1
            call gasbk(six,mg(j),iext,ethr,egas(ngas),bp,nbp,edep)
         endif
      enddo
   endif
   ! yield tables that do not cover the range of the reaction: first or
   ! last yield used outside the table, as heatr, groupr and acer do
   ! (DLA, IAEA, 25 Dec 2026)
   if (itemp.eq.1.and.ipass.eq.1) then
      do j=1,5
         if (nx1(j).gt.0) then
            write(strng,'(''mf6 mt'',i3,'' product'',i5,&
              &'': yield table from'',1p,e11.4,'' ev'')')&
              mth,izfam(j),xx1(j)
            call mess('gaspr',strng,&
              'first yield used from the start of the reaction')
         endif
         if (nx2(j).gt.0) then
            write(strng,'(''mf6 mt'',i3,'' product'',i5,&
              &'': yield table to'',1p,e11.4,'' ev'')')&
              mth,izfam(j),xx2(j)
            call mess('gaspr',strng,&
              'last yield used to the end of the reaction')
         endif
      enddo
   endif
  310 continue
   call tosend(nscr1,0,0,a(1))
   go to 270
  330 continue
   !--common grid (tolgr>0).  Second pass: the energies of the yield
   !--tables that are not nodes of the tape and the middle of every
   !--interval where a yield depends on the energy; between two nodes
   !--the cross sections and the yields are linear and the production
   !--is the parabola through the three values.  Third pass: the nodes
   !--that the tolerance needs.  Each pass computes only its new nodes.
   !--(DLA, IAEA, 25 Dec 2026)
   if (tolgr.gt.zero.and.ipass.lt.3.and.sum(ndep).gt.0.and.&
     (nbp.gt.0.or.edep.lt.emax)) then
      if (ipass.eq.1) then
         call gasg2(egas,kgas,kdo,sgas,ngas,bp,nbp,edep,nnew)
         ipass=2
         if (nnew.eq.0) ipass=3
      else
         call gasg3(egas,kgas,kdo,sgas,ngas,ndep,tolgr,nnew)
         ipass=3
      endif
      ! the reactions are read again only if there are new nodes; the
      ! values at the other nodes are kept
      if (nnew.gt.0) then
         imsg=0
         has16=0
         call repoz(nscr1)
         call tofend(nscr1,0,0,a(1))
         call tofend(nscr1,0,0,a(1))
         call contio(nscr1,0,0,a(1),nb,nw)
         call tosend(nscr1,0,0,a(1))
         go to 270
      endif
   endif
   nadd=0
   if (tolgr.gt.zero) then
      if (allocated(eadd)) deallocate(eadd)
      allocate(eadd(ngas+1))
      nyl=0
      nbs=0
      do i=1,ngas
         if (kgas(i).eq.1.or.kgas(i).eq.3) then
            nadd=nadd+1
            eadd(nadd)=egas(i)
            if (kgas(i).eq.1) nyl=nyl+1
            if (kgas(i).eq.3) nbs=nbs+1
         endif
      enddo
   endif
   if (itemp.eq.1)&
     write(nsyso,'(/'' *** means that the yield is '',&
     &''energy dependent'')')
   if (itemp.eq.1.and.tolgr.gt.zero.and.nadd.eq.0)&
     write(nsyso,'(/&
     &'' common grid: nodes added to the tape . '',i10)') nadd

   !--print out the gas-production results
   if (iprint.ne.0) then
      if (itemp.eq.1) then
         write(nsyso,'(/'' gas production versus energy'')')
         do i=1,ngas
           write(nsyso,'(1p,6e12.4)') egas(i),sgas(1,i),sgas(2,i),&
             sgas(3,i),sgas(4,i),sgas(5,i)
         enddo
      endif
   endif

   !--update the directory in file 1
   ! with tolgr>0, if nodes were added, the tape of this temperature
   ! goes to a scratch tape and is copied from it on the common grid
   ! (DLA, IAEA, 25 Dec 2026)
   nou=noutp
   if (tolgr.gt.zero.and.nadd.gt.0) then
      nou=nscr2
      call repoz(nscr2)
   endif
   call repoz(nscr1)
   nsec=0
   n203=0
   n204=0
   n205=0
   n206=0
   n207=0
   do jg=1,5
      idone=0
      i=0
      do while (i.lt.ngas.and.idone.eq.0)
         i=i+1
         ii=i
         if (sgas(jg,i).ne.zero) idone=1
      enddo
      if (idone.eq.1) then
         ! first point: the last zero (the first point if non-zero),
         ! as written below (DLA, IAEA, 22 Dec 2026)
         ii=max(ii-1,1)
         nsec=nsec+1
         if (jg.eq.1) n203=ngas-ii+1
         if (jg.eq.2) n204=ngas-ii+1
         if (jg.eq.3) n205=ngas-ii+1
         if (jg.eq.4) n206=ngas-ii+1
         if (jg.eq.5) n207=ngas-ii+1
      endif
   enddo
   call contio(nscr1,0,0,a(1),nb,nw)
   k=1+nw
   if (iverf.eq.4) nx=n2h
   if (iverf.ge.5) then
      call contio(nscr1,0,0,a(k),nb,nw)
      k=k+nw
   endif
   if (iverf.ge.6) then
      call contio(nscr1,0,0,a(k),nb,nw)
      k=k+nw
   endif
   call hdatio(nscr1,0,0,a(k),nb,nw)
   k=k+nw
   if (iverf.ne.4) nx=n2h
   do while (nb.ne.0)
      ! guard of the work array (DLA, IAEA, 22 Dec 2026)
      if (k+npage.gt.size(a)) call error('gaspr',&
        'mf1 description too long for the work array',' ')
      call moreio(nscr1,0,0,a(k),nb,nw)
      k=k+nw
   enddo
   nw=nx
   if (k+6*(nx+6).gt.size(a)) call error('gaspr',&
     'mf1 dictionary too long for the work array',' ')
   call dictio(nscr1,0,0,a(k),nb,nw)
   nold=0
   do i=1,nx
      j=k-1+6*(i-1)
      mfi=nint(a(j+3))
      mti=nint(a(j+4))
      if (mfi.eq.3.and.mti.ge.203.and.mti.le.207) nold=nold+1
   enddo
   if (nold.gt.0)&
     write(nsyso,'(/'' gas data on input pendf tape deleted'')')
   ! (DLA, IAEA, 25 Dec 2026)
   if (nold.gt.0.and.itemp.eq.1) call mess('gaspr',&
     'mt203-207 found on the input tape',&
     'replaced by the sections of this run')
   i=0
   idone=0
   do while (i.lt.nx.and.idone.eq.0)
      i=i+1
      j=k-1+6*(i-1)
      if (nint(a(j+3)).gt.3) idone=1
      if (nint(a(j+3)).eq.3.and.nint(a(j+4)).gt.200) idone=1
   enddo
   if (idone.eq.0) then
      j=k-1+6*nx
   else
      ni=6*(nsec-nold)
      nm=6*nx-j+k+5
      do i=1,nm
         a(6*nx+ni+k-i)=a(6*nx+k-i)
      enddo
   endif
   if (n203.ne.0) then
      a(j+1)=0
      a(j+2)=0
      a(j+3)=3
      a(j+4)=203
      ! NC counts the 3 header records (DLA, IAEA, 22 Dec 2026)
      a(j+5)=3+int((n203+2)/3)
      a(j+6)=1
      j=j+6
   endif
   if (n204.ne.0) then
      a(j+1)=0
      a(j+2)=0
      a(j+3)=3
      a(j+4)=204
      ! NC counts the 3 header records (DLA, IAEA, 22 Dec 2026)
      a(j+5)=3+int((n204+2)/3)
      a(j+6)=1
      j=j+6
   endif
   if (n205.ne.0) then
      a(j+1)=0
      a(j+2)=0
      a(j+3)=3
      a(j+4)=205
      ! NC counts the 3 header records (DLA, IAEA, 22 Dec 2026)
      a(j+5)=3+int((n205+2)/3)
      a(j+6)=1
      j=j+6
   endif
   if (n206.ne.0) then
      a(j+1)=0
      a(j+2)=0
      a(j+3)=3
      a(j+4)=206
      ! NC counts the 3 header records (DLA, IAEA, 22 Dec 2026)
      a(j+5)=3+int((n206+2)/3)
      a(j+6)=1
      j=j+6
   endif
   if (n207.ne.0) then
      a(j+1)=0
      a(j+2)=0
      a(j+3)=3
      a(j+4)=207
      ! NC counts the 3 header records (DLA, IAEA, 22 Dec 2026)
      a(j+5)=3+int((n207+2)/3)
      a(j+6)=1
      j=j+6
   endif
   nw=6
   k=1
   if (iverf.eq.4) a(6)=nx+nsec-nold
   call contio(0,nou,0,a(k),nb,nw)
   k=k+nw
   if (iverf.ge.5) then
      call contio(0,nou,0,a(k),nb,nw)
      k=k+nw
   endif
   if (iverf.ge.6) then
      call contio(0,nou,0,a(k),nb,nw)
      k=k+nw
   endif
   if (iverf.ne.4) a(k+5)=nx+nsec-nold
   call hdatio(0,nou,0,a(k),nb,nw)
   k=k+nw
   do while (nb.ne.0)
      call moreio(0,nou,0,a(k),nb,nw)
      k=k+nw
   enddo
   nw=nx+nsec-nold
   nw=nx+nsec-nold
   call dictio(0,nou,0,a(k),nb,nw)
   call tofend(nscr1,nou,0,a(1))
   call tofend(nscr1,nou,0,a(1))

   !--copy file 3 down to the gas production area
   idone=0
   do while (idone.eq.0)
      call contio(nscr1,0,0,b(1),nb,nw)
      mfb=mfh
      mtb=mth
      if (mth.gt.200.or.mth.eq.0) then
         idone=1
      else
         call contio(0,nou,0,b(1),nb,nw)
         call tosend(nscr1,nou,0,a(1))
      endif
   enddo

   !--write the gas production sections in file 3
   do jg=1,5
      i=0
      ifini=0
      do while (i.lt.ngas.and.ifini.eq.0)
         i=i+1
         ii=i
         if (sgas(jg,i).ne.zero) ifini=1
      enddo
      if (ifini.eq.1) then
         i=ii-1
         if (i.eq.0) i=1
         if (jg.eq.1) mth=203
         if (jg.eq.2) mth=204
         if (jg.eq.3) mth=205
         if (jg.eq.4) mth=206
         if (jg.eq.5) mth=207
         math=matd
         mfh=3
         a(1)=za
         a(2)=awr
         a(3)=0
         a(4)=0
         a(5)=0
         a(6)=0
         nw=6
         call contio(0,nou,0,a(1),nb,nw)
         np=ngas-i+1
         a(1)=0
         a(2)=0
         a(3)=0
         a(4)=0
         a(5)=1
         a(6)=np
         a(7)=np
         a(8)=2
         k=8
         istart=i
         idone=0
         do while (idone.eq.0)
            iend=ngas
            if ((iend-istart).ge.npage/2) iend=istart+npage/2-1
            j=k-1
            ib=istart-1
            do while (ib.lt.iend)
               j=j+2
               ib=ib+1
               a(j)=egas(ib)
               a(j+1)=sigfig(sgas(jg,ib),7,0)
            enddo
            nw=j+1
            if (k.ne.0) then
               k=0
               call tab1io(0,nou,0,a(1),nb,nw)
            else
               call moreio(0,nou,0,a(1),nb,nw)
            endif
            if (nb.eq.0) then
               idone=1
            else
               istart=iend+1
            endif
         enddo
         call asend(nou,0)
      endif
   enddo

   !--copy rest of this temperature to output file
   !--delete any gas sections on the input pend file
   mfh=mfb
   mth=mtb
   nw=6
  520 continue
   if (mfh.eq.0) go to 530
   if (mth.ge.203.and.mth.le.207) go to 525
   call contio(0,nou,0,b(1),nb,nw)
   call tosend(npend,nou,0,a(1))
   call contio(npend,0,0,b(1),nb,nw)
   go to 520
  525 continue
   call tosend(npend,0,0,a(1))
   call contio(npend,0,0,b(1),nb,nw)
   go to 520
  530 continue
   call contio(0,nou,0,b(1),nb,nw)
   call tomend(npend,nou,0,a(1))
   if (tolgr.gt.zero.and.nadd.gt.0)&
     call ggrid(nscr2,noutp,eadd,nadd,nyl,nbs,itemp)
   go to 225
  550 continue
   call contio(0,noutp,0,b(1),nb,nw)

   !--finished
   call closz(nendf)
   call closz(npend)
   call closz(noutp)
   call closz(nscr1)
   if (tolgr.gt.zero) call closz(nscr2)
   write(nsyso,'(/'' found'',i2,'' temperatures'')') itemp-1
   call timer(time)
   write(nsyso,'(69x,f8.1,''s''/1x,7(''**********''),&
     &''*******'')') time

   deallocate(egas)
   deallocate(sgas)
   if (allocated(kgas)) deallocate(kgas)
   if (allocated(kdo)) deallocate(kdo)
   if (allocated(bp)) deallocate(bp)
   if (allocated(eadd)) deallocate(eadd)

   return
   end subroutine gaspr

   subroutine gas6y(nendf,matd,mt,six,l0,nmax,k203,k204,k205,k206,k207,&
     imsg)
   !-------------------------------------------------------------------
   ! Read the yields of the light charged particles (1001, 1002, 1003,
   ! 2003, 2004) of File 6, section mt, into six starting at l0 and
   ! return their locations (0 if the particle is not given).  Used
   ! for MT51-91 with LR=1 (breakup particles given in File 6).
   ! (DLA, IAEA, Oct 2026)
   ! imsg=1: message for yield tables with interpolation laws other
   ! than lin-lin (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   use endf  ! provides endf routines and variables
   use util  ! provides error,mess
   ! externals
   integer::nendf,matd,mt,l0,nmax,k203,k204,k205,k206,k207,imsg
   real(kr)::six(*)
   ! internals
   integer::nb,nw,nk,ik,izap,law,ll,ne,ie,nmu,imu,lsix,i,mfd,mtd,kold,knew,ksum
   integer::intl
   character(len=60)::strng
   real(kr),dimension(:),allocatable::a

   allocate(a(500000))
   k203=0
   k204=0
   k205=0
   k206=0
   k207=0
   lsix=l0
   call sumdrop(l0)
   call repoz(nendf)
   mfd=6
   mtd=mt
   call findf(matd,mfd,mtd,nendf)
   call contio(nendf,0,0,a(1),nb,nw)
   nk=n1h
   do ik=1,nk
      call tab1io(nendf,0,0,a(1),nb,nw)
      izap=nint(c1h)
      law=l2h
      ll=1+nw
      do while (nb.ne.0)
         ! guard of the work array (DLA, IAEA, 22 Dec 2026)
         if (ll+npage.gt.size(a)) call error('gas6y',&
           'mf6 yield too long for the work array',' ')
         call moreio(nendf,0,0,a(ll),nb,nw)
         ll=ll+nw
      enddo
      nw=ll-1
      if (izap.eq.1001.or.izap.eq.1002.or.izap.eq.1003.or.&
        izap.eq.2003.or.izap.eq.2004) then
         if (imsg.eq.1) then
            intl=intlaw(a)
            if (intl.ne.2) then
               write(strng,'(''yield of zap='',i5,'' in mf6/mt'',i3,&
                 &'' has int='',i2)') izap,mt,intl
               call mess('gas6y',strng,&
                 'used with its law at the mt1 points')
            endif
         endif
         if (lsix+nw.gt.nmax)&
           call error('gas6y','storage for mf6 yields exceeded',&
             'increase nsixmx')
         do i=1,nw
            six(lsix+i-1)=a(i)
         enddo
         ! a particle given in more than one subsection: sum the
         ! yields (IAEA, Oct 2026)
         kold=0
         if (izap.eq.1001) kold=k203
         if (izap.eq.1002) kold=k204
         if (izap.eq.1003) kold=k205
         if (izap.eq.2003) kold=k206
         if (izap.eq.2004) kold=k207
         knew=lsix
         lsix=lsix+nw
         if (kold.gt.0) then
            ksum=0
            call sumtab(six,kold,knew,lsix,nmax,ksum)
            knew=ksum
         endif
         if (izap.eq.1001) k203=knew
         if (izap.eq.1002) k204=knew
         if (izap.eq.1003) k205=knew
         if (izap.eq.2003) k206=knew
         if (izap.eq.2004) k207=knew
      endif
      if (law.eq.6) then
         call contio(nendf,0,0,a,nb,nw)
      else if (law.eq.1.or.law.eq.2.or.law.eq.5) then
         call tab2io(nendf,0,0,a,nb,nw)
         ne=n2h
         do ie=1,ne
            call listio(nendf,0,0,a,nb,nw)
            do while (nb.ne.0)
               call moreio(nendf,0,0,a,nb,nw)
            enddo
         enddo
      else if (law.eq.7) then
         call tab2io(nendf,0,0,a,nb,nw)
         ne=n2h
         do ie=1,ne
            call tab2io(nendf,0,0,a,nb,nw)
            nmu=n2h
            do imu=1,nmu
               call tab1io(nendf,0,0,a,nb,nw)
               do while (nb.ne.0)
                  call moreio(nendf,0,0,a,nb,nw)
               enddo
            enddo
         enddo
      endif
   enddo
   deallocate(a)
   return
   end subroutine gas6y

   subroutine gas5y(six,lsix,nmax,np5,pz5,pl5,za,zain,ideco,mt5opt,&
     l203,l204,l205,l206,l207)
   !-------------------------------------------------------------------
   ! MF6/MT5: check the charge and nucleon balance of the product
   ! yields, decide whether the particle-unstable residuals (Be-8,
   ! Li-8, ...) are decayed, and build the total yield tables of
   ! p, d, t, He-3 and He-4 (all products with the same ZAP summed,
   ! plus the decay products of the residuals if decayed) on the union
   ! energy grid of all the product yields.  The tables are stored in
   ! six from lsix on (lin-lin); lsix is updated and l203..l207 point
   ! to them (0 if the yield is zero).
   !    RZ(E) = sum_i Y_i(E)*Z_i / (Z_target+Z_projectile)
   !    RA(E) = sum_i Y_i(E)*A_i / (A_target+A_projectile)
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util   ! provides error,mess
   use endf   ! provides terpa
   ! externals
   integer::lsix,nmax,np5,ideco,mt5opt,l203,l204,l205,l206,l207
   integer::pz5(*),pl5(*)
   real(kr)::six(*),za,zain
   ! internals
   integer::iza,izt,iat,izi,izc,iac,i,j,k,l,nr,np,nx,ng,idis,iu,idec
   integer::nun,lg(5),igas(5),nnz,iun(20)
   integer,dimension(:),allocatable::ipp,irp
   real(kr),dimension(:),allocatable::xg,yi
   real(kr)::sz,sa,rz,ra,rzmin,rzmax,ramin,ramax,ezmin,ezmax,eamin,eamax
   real(kr)::xnext,yy,g,dy(5),ymaxun
   real(kr)::xmin,xmax,x1,y1,xl,yl
   integer::j0,intl
   character(len=70)::strng
   character(len=9)::c9a,c9b
   character(len=7)::c7a,c7b
   real(kr),parameter::tol=0.05e0_kr
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1
   data igas/1001,1002,1003,2003,2004/

   iza=nint(za)
   izt=iza/1000
   iat=mod(iza,1000)
   izi=nint(zain)
   izc=izt+izi/1000
   iac=iat+mod(izi,1000)
   if (iat.eq.0) iac=0

   !--union energy grid of all the product yields; an energy where
   !--a yield is discontinuous gets an extra point just below it
   nx=0
   do i=1,np5
      nx=nx+2*nint(six(pl5(i)+5))+2
   enddo
   allocate(xg(nx))
   !--a yield that starts (ends) with a non-zero value inside the
   !--range of the other products: step in the totals (was a ramp from
   !--(to) the next union point), message (DLA, IAEA, 22 Dec 2026)
   xmin=1.e30_kr
   xmax=0
   do i=1,np5
      l=pl5(i)
      j0=l+6+2*nint(six(l+4))
      np=nint(six(l+5))
      xmin=min(xmin,six(j0))
      xmax=max(xmax,six(j0+2*np-2))
   enddo
   ng=0
   do i=1,np5
      l=pl5(i)
      j0=l+6+2*nint(six(l+4))
      np=nint(six(l+5))
      x1=six(j0)
      y1=six(j0+1)
      xl=six(j0+2*np-2)
      yl=six(j0+2*np-1)
      if (y1.ne.zero.and.x1.gt.xmin*(one+eps)) then
         ng=ng+1
         xg(ng)=x1*(one-eps)
      endif
      if (yl.ne.zero.and.shade*xl.lt.xmax) then
         ng=ng+1
         xg(ng)=shade*xl
         write(strng,'(''yield of zap='',i6,'' in mf6/mt5 ends at'',&
           &1p,e11.4,'' eV'')') pz5(i),xl
         call mess('gas5y',strng,&
           'non-zero; zero above (evaluation issue)')
      endif
      intl=intlaw(six(l))
      if (intl.ne.2) then
         write(strng,'(''yield of zap='',i6,'' in mf6/mt5 has int='',&
           &i2)') pz5(i),intl
         call mess('gas5y',strng,&
           'used with its law at the mt1 points')
      endif
   enddo
   do i=1,np5
      l=pl5(i)
      nr=nint(six(l+4))
      np=nint(six(l+5))
      do j=1,np
         k=l+6+2*nr+2*(j-1)
         ng=ng+1
         xg(ng)=six(k)
         if (j.lt.np) then
            if (six(k+2).eq.six(k)) then
               ng=ng+1
               xg(ng)=six(k)*(one-eps)
            endif
         endif
      enddo
   enddo
   call shsort(xg,ng)
   j=1
   do i=2,ng
      if (xg(i).ne.xg(j)) then
         j=j+1
         xg(j)=xg(i)
      endif
   enddo
   ng=j

   !--balance at every grid energy
   allocate(ipp(np5))
   allocate(irp(np5))
   allocate(yi(np5))
   rzmin=1.e10_kr
   rzmax=-1
   ramin=1.e10_kr
   ramax=-1
   ezmin=0
   ezmax=0
   eamin=0
   eamax=0
   nun=0
   ymaxun=0
   do i=1,np5
      ipp(i)=2
      irp(i)=1
      call decgas(pz5(i),dy,iu,ideco)
      if (iu.eq.1) nun=nun+1
   enddo
   do k=1,ng
      sz=0
      sa=0
      do i=1,np5
         call terpa(yi(i),xg(k),xnext,idis,six(pl5(i)),ipp(i),irp(i))
         sz=sz+yi(i)*(pz5(i)/1000)
         sa=sa+yi(i)*mod(pz5(i),1000)
         call decgas(pz5(i),dy,iu,ideco)
         if (iu.eq.1.and.yi(i).gt.ymaxun) ymaxun=yi(i)
      enddo
      if (sz.gt.zero.or.sa.gt.zero) then
         if (izc.gt.0) then
            rz=sz/izc
            if (rz.lt.rzmin) then
               rzmin=rz
               ezmin=xg(k)
            endif
            if (rz.gt.rzmax) then
               rzmax=rz
               ezmax=xg(k)
            endif
         endif
         if (iac.gt.0) then
            ra=sa/iac
            if (ra.lt.ramin) then
               ramin=ra
               eamin=xg(k)
            endif
            if (ra.gt.ramax) then
               ramax=ra
               eamax=xg(k)
            endif
         endif
      endif
   enddo

   !--decide on the unstable residuals (once per material);
   !--only the residuals selected by ideco are considered
   ! mt5opt 0 never, 1 charge balance, 2 always (DLA, IAEA, 23 Oct 2026)
   if (ideco.ge.2) then
      idec=0
   else if (mt5opt.eq.2) then
      idec=1
   else if (mt5opt.eq.0) then
      idec=0
   else
      idec=0
      if (nun.gt.0.and.rzmax.le.one+tol) idec=1
   endif
   write(nsyso,'(/'' mf6/mt5 balance:  ZA(compound) ='',i7,&
     &''   products ='',i4)') 1000*izc+iac,np5
   ! (rfm9, rfm7: the fixed formats gave asterisks, or two numbers
   ! without a blank between them, for the yields of 1e3 to 1e9 that
   ! some evaluations have where the mt5 cross section is zero; DLA,
   ! IAEA, 25 Dec 2026)
   if (rzmax.ge.zero) then
      c9a=rfm9(rzmin)
      c9b=rfm9(rzmax)
      write(nsyso,'(''   RZ min/max ='',2a9,&
        &''   at E ='',1p,2e11.3,'' eV'')') c9a,c9b,ezmin,ezmax
   endif
   if (ramax.ge.zero) then
      c9a=rfm9(ramin)
      c9b=rfm9(ramax)
      write(nsyso,'(''   RA min/max ='',2a9,&
        &''   at E ='',1p,2e11.3,'' eV'')') c9a,c9b,eamin,eamax
   endif
   write(nsyso,'(''   products (zap):'',10i6/(18x,10i6))')&
     (pz5(i),i=1,np5)
   if (nun.gt.0) then
      k=0
      do i=1,np5
         call decgas(pz5(i),dy,iu,ideco)
         if (iu.eq.1.and.k.lt.20) then
            k=k+1
            iun(k)=pz5(i)
         endif
      enddo
      write(nsyso,'(''   unstable residuals:'',10i6/(21x,10i6))')&
        (iun(i),i=1,k)
      c9a=rfm9(ymaxun)
      write(nsyso,'(''   max yield of an unstable residual:'',a9)')&
        c9a
      if (idec.eq.1) then
         write(nsyso,'(''   unstable residuals decayed (mt5opt='',&
           &i1,'')'')') mt5opt
      else
         write(nsyso,'(''   unstable residuals NOT decayed (mt5opt='',&
           &i1,'')'')') mt5opt
      endif
      if (mt5opt.eq.1.and.idec.eq.0) then
         c7a=rfm7(rzmax)
         write(strng,'(''mt5 charge balance RZ max='',a7,&
           &'' > 1+tol'')') c7a
         call mess('gas5y',strng,&
           'unstable residuals in mf6/mt5 not decayed')
      endif
   else if (ideco.ge.2) then
      write(nsyso,'(''   residual decays not requested (idec='',&
        &i1,'')'')') ideco
   else
      write(nsyso,'(''   no particle-unstable residuals'')')
   endif
   if (rzmax.ge.zero.and.(rzmin.lt.one-tol.or.rzmax.gt.one+tol)) then
      c7a=rfm7(rzmin)
      c7b=rfm7(rzmax)
      write(strng,'(''mt5 charge balance RZ ='',a7,'' -'',a7)')&
        c7a,c7b
      call mess('gas5y',strng,'mf6/mt5 product yields not balanced')
   endif
   if (ramax.ge.zero.and.(ramin.lt.one-tol.or.ramax.gt.one+tol)) then
      c7a=rfm7(ramin)
      c7b=rfm7(ramax)
      write(strng,'(''mt5 nucleon balance RA ='',a7,'' -'',a7)')&
        c7a,c7b
      call mess('gas5y',strng,'mf6/mt5 product yields not balanced')
   endif

   !--total gas yield tables
   do j=1,5
      lg(j)=0
      if (lsix+6+2+2*ng.gt.nmax)&
        call error('gas5y','storage for mf6/mt5 yields exceeded',&
          'increase nsixmx')
      do i=1,np5
         ipp(i)=2
         irp(i)=1
      enddo
      nnz=0
      do k=1,ng
         g=0
         do i=1,np5
            if (pz5(i).eq.igas(j)) then
               call terpa(yy,xg(k),xnext,idis,six(pl5(i)),ipp(i),irp(i))
               g=g+yy
            else if (idec.eq.1) then
               call decgas(pz5(i),dy,iu,ideco)
               if (iu.eq.1.and.dy(j).ne.zero) then
                  call terpa(yy,xg(k),xnext,idis,six(pl5(i)),&
                    ipp(i),irp(i))
                  g=g+dy(j)*yy
               endif
            endif
         enddo
         six(lsix+8+2*(k-1))=xg(k)
         six(lsix+9+2*(k-1))=g
         if (g.ne.zero) nnz=nnz+1
      enddo
      if (nnz.gt.0) then
         six(lsix)=0
         six(lsix+1)=0
         six(lsix+2)=0
         six(lsix+3)=0
         six(lsix+4)=1
         six(lsix+5)=ng
         six(lsix+6)=ng
         six(lsix+7)=2
         lg(j)=lsix
         ! components of the total, used at the mt1 points with their
         ! own laws (DLA, IAEA, 22 Dec 2026)
         call sumnew(lsix)
         do i=1,np5
            if (pz5(i).eq.igas(j)) then
               call sumadd(pl5(i),one)
            else if (idec.eq.1) then
               call decgas(pz5(i),dy,iu,ideco)
               if (iu.eq.1.and.dy(j).ne.zero) call sumadd(pl5(i),dy(j))
            endif
         enddo
         lsix=lsix+8+2*ng
      endif
   enddo
   l203=lg(1)
   l204=lg(2)
   l205=lg(3)
   l206=lg(4)
   l207=lg(5)
   deallocate(xg,yi,ipp,irp)
   return
   end subroutine gas5y

   function rfm9(x) result(s)
   !-------------------------------------------------------------------
   ! x in a field of nine characters for the listing: f9.4 below 1000
   ! (as before), a number with exponent above (the fixed format gave
   ! asterisks from 1e4 and no blank between two numbers from 1000).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::x
   character(len=9)::s
   ! internals
   real(kr),parameter::big=999.99995e0_kr

   if (abs(x).lt.big) then
      write(s,'(f9.4)') x
   else
      write(s,'(1p,e9.2)') x
   endif
   return
   end function rfm9

   function rfm7(x) result(s)
   !-------------------------------------------------------------------
   ! x in a field of seven characters for the messages: f7.3 below
   ! 100 (as before), a number with exponent above, so that there is
   ! always a blank before it.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::x
   character(len=7)::s
   ! internals
   real(kr),parameter::big=99.9995e0_kr

   if (abs(x).lt.big) then
      write(s,'(f7.3)') x
   else
      write(s,'(1p,e7.0)') x
   endif
   return
   end function rfm7

   subroutine sumtab(six,ka,kb,lsix,nmax,kc)
   !-------------------------------------------------------------------
   ! Sum of two TAB1 yield tables stored in six at ka and kb (lin-lin
   ! on the union grid, zero outside each table).  The result is
   ! stored from lsix on; kc returns its location and lsix is updated.
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   use util  ! provides error
   use endf  ! provides terpa
   ! externals
   integer::ka,kb,lsix,nmax,kc
   real(kr)::six(*)
   ! internals
   integer::na,nb,ng,i,j,ipa,ira,ipb,irb,idis,nx
   real(kr)::ya,yb,xnext,xmin,xmax
   real(kr),dimension(:),allocatable::xg
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   na=nint(six(ka+5))
   nb=nint(six(kb+5))
   ! steps of the tables (repeated energies) and non-zero ends inside
   ! the range of the other table get a point on each side (they were
   ! merged into ramps) (DLA, IAEA, 22 Dec 2026)
   allocate(xg(2*(na+nb)+4))
   nx=0
   call sumtx(six(ka),xg,nx)
   call sumtx(six(kb),xg,nx)
   xmin=min(six(ka+6+2*nint(six(ka+4))),six(kb+6+2*nint(six(kb+4))))
   xmax=max(six(ka+4+2*nint(six(ka+4))+2*na),&
     six(kb+4+2*nint(six(kb+4))+2*nb))
   call sumte(six(ka),xmin,xmax,xg,nx)
   call sumte(six(kb),xmin,xmax,xg,nx)
   call shsort(xg,nx)
   ng=1
   do i=2,nx
      if (xg(i).ne.xg(ng)) then
         ng=ng+1
         xg(ng)=xg(i)
      endif
   enddo
   if (lsix+8+2*ng.gt.nmax)&
     call error('sumtab','storage for mf6 yields exceeded',' ')
   kc=lsix
   six(kc)=0
   six(kc+1)=0
   six(kc+2)=0
   six(kc+3)=0
   six(kc+4)=1
   six(kc+5)=ng
   six(kc+6)=ng
   six(kc+7)=2
   ipa=2
   ira=1
   ipb=2
   irb=1
   do j=1,ng
      call terpa(ya,xg(j),xnext,idis,six(ka),ipa,ira)
      call terpa(yb,xg(j),xnext,idis,six(kb),ipb,irb)
      six(kc+8+2*(j-1))=xg(j)
      six(kc+9+2*(j-1))=ya+yb
   enddo
   ! components of the sum, used at the mt1 points with their own laws
   ! (DLA, IAEA, 22 Dec 2026)
   call sumnew(kc)
   call sumcp(ka)
   call sumcp(kb)
   lsix=lsix+8+2*ng
   deallocate(xg)
   return
   end subroutine sumtab

   subroutine decgas(iz,dy,iu,idec)
   !-------------------------------------------------------------------
   ! Gas products (p, d, t, He-3, He-4) of the decay of an unstable
   ! light residual iz=1000*Z+A.  iu=1 if iz is decayed for the option
   ! idec, 0 otherwise.  (DLA, IAEA, Oct 2026)
   !    idec=0: prompt break-up only (numbering since 23 Oct 2026)
   !    idec=1: prompt break-up and beta-delayed decays
   !    idec=2,3: no decays
   ! prompt break-up:
   !    Be-8 -> 2a         B-9 -> p+2a        He-5 -> n+a
   !    Li-5 -> p+a        H-4 -> t+n         Li-4 -> p+He-3
   !    Be-6 -> 2p+a       B-7 -> 3p+a        H-5 -> t+2n
   !    H-6 -> t+3n        H-7 -> t+4n (DLA, IAEA, 10 Nov 2026c)
   ! beta-delayed:
   !    Li-8 (beta-) -> Be-8* -> 2a      B-8 (beta+) -> Be-8* -> 2a
   !    Li-9 (beta-) -> 50.8% n+2a, 49.2% Be-9
   !    Li-10 -> n + Li-9 (unbound, prompt; the neutron is not a gas
   !    particle), then Li-9 as above (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::iz,iu,idec
   real(kr)::dy(5)
   ! internals
   integer::icl
   real(kr),parameter::pnli9=0.508e0_kr

   dy=0
   iu=1
   icl=1
   select case (iz)
   case (4008)
      dy(5)=2
   case (3008,5008)
      dy(5)=2
      icl=2
   case (5009)
      dy(1)=1
      dy(5)=2
   case (2005)
      dy(5)=1
   case (3005)
      dy(1)=1
      dy(5)=1
   case (1004)
      dy(3)=1
   ! H-5, H-6, H-7 (given e.g. in JENDL-5 Be-7, Be-10 mt5): one triton
   ! (DLA, IAEA, 10 Nov 2026c)
   case (1005,1006,1007)
      dy(3)=1
   case (3004)
      dy(1)=1
      dy(4)=1
   case (4006)
      dy(1)=2
      dy(5)=1
   case (5007)
      dy(1)=3
      dy(5)=1
   ! Li-10 breaks up at once into n + Li-9; its alphas are those of
   ! the beta decay of Li-9 (DLA, IAEA, 25 Dec 2026)
   case (3009,3010)
      dy(5)=2*pnli9
      icl=2
   case default
      iu=0
   end select
   if (iu.eq.1) then
      if (idec.ge.2.or.(idec.eq.0.and.icl.eq.2)) then
         iu=0
         dy=0
      endif
   endif
   return
   end subroutine decgas

   subroutine acrsel(mth,iza,izai,nm6,mt6,nm4,mt4,fam,&
     mpmin,mpmax,mdmin,mdmax,mtmin,mtmax,m3min,m3max,m4min,m4max,&
     mf6mt5,lmf6,dy)
   !-------------------------------------------------------------------
   ! Selection of the acer-equivalent particle production (idec=3)
   ! for reaction mth, following acer (acefc, routines first and
   ! acelcp): all the light-particle subsections of file 6 with their
   ! yields; file-4 two-body levels mt600-648, 650-698, 700-748,
   ! 750-798, 800-848 and neutron capture mt102 on targets up to He-3:
   ! ONE particle per reaction with yield 1, the first of p, d, t,
   ! He-3, He-4 found among the emitted particle and the light
   ! residual (Be-8 counted as He-4); no lr flags, no residual decays;
   ! mt103-107 replaced by their levels when present.
   !    lmf6=-1  reaction not used
   !    lmf6= 0  constant yields dy(1:5) (p,d,t,He-3,He-4)
   !    lmf6= 1  use the particle yields of file 6, section mth
   !    lmf6= 2  mt5 with mf6: use the mf6/mt5 yield tables
   ! (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::mth,iza,izai,nm6,mt6(*),nm4,mt4(*),fam(5),lmf6,mf6mt5
   integer::mpmin,mpmax,mdmin,mdmax,mtmin,mtmax,m3min,m3max,m4min,m4max
   real(kr)::dy(5)
   ! internals
   integer::i,in6,in4,ifam,izr
   integer::lp(5)
   data lp/1001,1002,1003,2003,2004/

   dy=0
   lmf6=-1
   if (mth.eq.5) then
      if (mf6mt5.eq.1) lmf6=2
      return
   endif
   in6=0
   do i=1,nm6
      if (mt6(i).eq.mth) in6=1
   enddo
   in4=0
   do i=1,nm4
      if (mt4(i).eq.mth) in4=1
   enddo
   ifam=0
   if (mth.ge.mpmin.and.mth.le.mpmax) ifam=1
   if (mth.ge.mdmin.and.mth.le.mdmax) ifam=2
   if (mth.ge.mtmin.and.mth.le.mtmax) ifam=3
   if (mth.ge.m3min.and.mth.le.m3max) ifam=4
   if (mth.ge.m4min.and.mth.le.m4max) ifam=5
   !--summed mt103-107: replaced by the levels if present
   if (mth.ge.103.and.mth.le.107) then
      if (fam(mth-102).eq.1) return
      if (in6.eq.1) lmf6=1
      return
   endif
   izr=0
   if (mth.eq.102) then
      if (izai.ne.1.or.iza+izai.gt.2004) return
      izr=iza+izai
   else if (in6.eq.1) then
      lmf6=1
      return
   else if (in4.eq.1.and.ifam.gt.0) then
      ! two-body levels (the continuum mt649, 699, ... excluded)
      if (mth.eq.mpmax.or.mth.eq.mdmax.or.mth.eq.mtmax.or.&
        mth.eq.m3max.or.mth.eq.m4max) return
      izr=iza+izai-lp(ifam)
      dy(ifam)=1
   else
      return
   endif
   do i=1,5
      if (izr.eq.lp(i)) dy(i)=dy(i)+1
   enddo
   if (izr.eq.4008) dy(5)=dy(5)+2
   ! acer keeps one particle (the first type found) with yield 1
   do i=1,5
      if (dy(i).gt.0) then
         dy=0
         dy(i)=1
         lmf6=0
         return
      endif
   enddo
   return
   end subroutine acrsel

   subroutine sumtx(t,xg,nx)
   !-------------------------------------------------------------------
   ! Energies of the TAB1 table t appended to xg; a repeated energy
   ! (step) gets a point just below it.  (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::nx
   real(kr)::t(*),xg(*)
   ! internals
   integer::nr,np,j0,j
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::one=1

   nr=nint(t(5))
   np=nint(t(6))
   j0=6+2*nr
   do j=1,np
      nx=nx+1
      xg(nx)=t(j0+2*j-1)
      if (j.lt.np) then
         if (t(j0+2*j+1).eq.t(j0+2*j-1)) then
            nx=nx+1
            xg(nx)=t(j0+2*j-1)*(one-eps)
         endif
      endif
   enddo
   return
   end subroutine sumtx

   subroutine sumte(t,xmin,xmax,xg,nx)
   !-------------------------------------------------------------------
   ! Non-zero ends of the TAB1 table t inside (xmin,xmax): a point just
   ! below its first energy and one where terpa gives zero above its
   ! last energy.  (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::nx
   real(kr)::t(*),xmin,xmax,xg(*)
   ! internals
   integer::nr,np,j0
   real(kr),parameter::eps=1.e-9_kr
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   nr=nint(t(5))
   np=nint(t(6))
   j0=6+2*nr
   if (t(j0+2).ne.zero.and.t(j0+1).gt.xmin*(one+eps)) then
      nx=nx+1
      xg(nx)=t(j0+1)*(one-eps)
   endif
   if (t(j0+2*np).ne.zero.and.shade*t(j0+2*np-1).lt.xmax) then
      nx=nx+1
      xg(nx)=shade*t(j0+2*np-1)
   endif
   return
   end subroutine sumte

   integer function intlaw(t)
   !-------------------------------------------------------------------
   ! Interpolation law of the TAB1 table t: 2 if lin-lin everywhere,
   ! otherwise the first law other than 2.  (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::t(*)
   ! internals
   integer::nr,i

   nr=nint(t(5))
   intlaw=2
   do i=1,nr
      if (nint(t(6+2*i)).ne.2) then
         intlaw=nint(t(6+2*i))
         return
      endif
   enddo
   return
   end function intlaw

   subroutine sumnew(k)
   !-------------------------------------------------------------------
   ! Register the table at six(k) as a sum of other tables; its
   ! components are added with sumadd or sumcp.  (DLA, IAEA, 22 Dec
   ! 2026)
   !-------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::k

   if (nsum.ge.nsmx) call error('sumnew',&
     'too many sums of yield tables','increase nsmx')
   nsum=nsum+1
   sumk(nsum)=k
   sum0(nsum)=ncomp+1
   sumn(nsum)=0
   return
   end subroutine sumnew

   subroutine sumadd(k,c)
   !-------------------------------------------------------------------
   ! Add the table at six(k) with the coefficient c to the last sum
   ! registered.  (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::k
   real(kr)::c

   if (ncomp.ge.ncsmx) call error('sumadd',&
     'too many components of yield sums','increase ncsmx')
   ncomp=ncomp+1
   cmpk(ncomp)=k
   cmpc(ncomp)=c
   sumn(nsum)=sumn(nsum)+1
   return
   end subroutine sumadd

   subroutine sumcp(k)
   !-------------------------------------------------------------------
   ! Add the table at six(k) to the last sum registered: its own
   ! components if it is a sum itself, otherwise the table.
   ! (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::k
   ! internals
   integer::is,i,i0,n
   real(kr),parameter::one=1

   is=sumfind(k)
   if (is.eq.0) then
      call sumadd(k,one)
   else
      ! the components are copied: the last sum is registered after it
      i0=sum0(is)
      n=sumn(is)
      do i=i0,i0+n-1
         call sumadd(cmpk(i),cmpc(i))
      enddo
   endif
   return
   end subroutine sumcp

   subroutine sumdrop(l0)
   !-------------------------------------------------------------------
   ! Forget the sums stored in six from l0 on (the storage is used
   ! again).  (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::l0

   do while (nsum.gt.0)
      if (sumk(nsum).lt.l0) exit
      ncomp=sum0(nsum)-1
      nsum=nsum-1
   enddo
   return
   end subroutine sumdrop

   integer function sumfind(k)
   !-------------------------------------------------------------------
   ! Index of the sum stored at six(k) (0 if the table is not a sum).
   ! (DLA, IAEA, 22 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::k
   ! internals
   integer::is

   sumfind=0
   do is=nsum,1,-1
      if (sumk(is).eq.k) then
         sumfind=is
         return
      endif
   enddo
   return
   end function sumfind

   real(kr) function gyld(six,k,e,iext,kext,xk)
   !-------------------------------------------------------------------
   ! Yield of the table at six(k) at the energy e: if the table is a
   ! sum, the sum of its components, each interpolated with its own
   ! law; otherwise the table with its law.  (DLA, IAEA, 22 Dec 2026)
   ! iext=1 (exclusive reaction): a table that starts above or ends
   ! below e with a yield different from zero gives its first or last
   ! yield there (zero with iext=0).  kext returns 1 when a first
   ! yield was used below its table, 2 when a last yield was used
   ! above it, 0 otherwise; xk is the energy where that table starts
   ! or ends.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::k,iext,kext
   real(kr)::six(*),e,xk
   ! internals
   integer::is,i,i1,i2,kc
   real(kr)::y,c

   kext=0
   xk=0
   is=sumfind(k)
   if (is.eq.0) then
      i1=0
      i2=0
   else
      i1=sum0(is)
      i2=sum0(is)+sumn(is)-1
   endif
   gyld=0
   do i=i1,i2
      if (is.eq.0) then
         kc=k
         c=1
      else
         kc=cmpk(i)
         c=cmpc(i)
      endif
      call gyld1(six(kc),e,iext,kext,xk,y)
      gyld=gyld+c*y
   enddo
   return
   end function gyld

   subroutine gyld1(t,e,iext,kext,xk,y)
   !-------------------------------------------------------------------
   ! Yield y of the TAB1 table t at the energy e, with its law; see
   ! gyld for iext, kext and xk.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   use endf ! provides terpa
   ! externals
   integer::iext,kext
   real(kr)::t(*),e,xk,y
   ! internals
   integer::nr,np,j0,ip,ir,idis
   real(kr)::xnext
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::zero=0

   nr=nint(t(5))
   np=nint(t(6))
   j0=6+2*nr
   if (iext.eq.1.and.np.ge.1) then
      if (e.lt.t(j0+1).and.t(j0+2).ne.zero) then
         y=t(j0+2)
         kext=1
         xk=t(j0+1)
         return
      endif
      if (e.ge.shade*t(j0+2*np-1).and.t(j0+2*np).ne.zero) then
         y=t(j0+2*np)
         kext=2
         xk=t(j0+2*np-1)
         return
      endif
   endif
   ip=2
   ir=1
   call terpa(y,e,xnext,idis,t,ip,ir)
   return
   end subroutine gyld1

   real(kr) function eprn(e)
   !-------------------------------------------------------------------
   ! The energy e as the tape can hold it: nine digits between 0.1 eV
   ! and 10 MeV, seven outside (as heatr).  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   ! internals

   ! the shared rule of util: nine digits from 1 eV to 9.99 MeV, eight
   ! from 0.1 to 1 eV, seven outside (DLA, IAEA, 26 Dec 2026)
   eprn=eprt(e,0)
   return
   end function eprn

   real(kr) function eshd(e,idir)
   !-------------------------------------------------------------------
   ! Energy one unit of the last digit below (idir=-1) or above
   ! (idir=1) e as the tape can hold it (see eprn).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   use util ! provides sigfig
   ! externals
   real(kr)::e
   integer::idir
   ! internals

   ! the shared rule of util (DLA, IAEA, 26 Dec 2026)
   eshd=eprt(e,idir)
   return
   end function eshd

   subroutine addbp(x,elo,ehi,bp,nbp)
   !-------------------------------------------------------------------
   ! Append x to the list of candidate nodes bp if elo < x <= ehi.
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::nbp
   real(kr)::x,elo,ehi
   real(kr),dimension(:),allocatable::bp
   ! internals
   real(kr),dimension(:),allocatable::t

   if (x.le.elo.or.x.gt.ehi) return
   if (.not.allocated(bp)) allocate(bp(10000))
   if (nbp.ge.size(bp)) then
      allocate(t(2*size(bp)))
      t(1:nbp)=bp(1:nbp)
      call move_alloc(t,bp)
   endif
   nbp=nbp+1
   bp(nbp)=x
   return
   end subroutine addbp

   subroutine gasbk(six,k,iext,elo,ehi,bp,nbp,edep)
   !-------------------------------------------------------------------
   ! Candidate nodes of the common grid from the yield table at six(k)
   ! (from its components if it is a sum of tables).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::k,iext,nbp
   real(kr)::six(*),elo,ehi,edep
   real(kr),dimension(:),allocatable::bp
   ! internals
   integer::is,i

   is=sumfind(k)
   if (is.eq.0) then
      call gasb1(six(k),iext,elo,ehi,bp,nbp,edep)
   else
      do i=sum0(is),sum0(is)+sumn(is)-1
         call gasb1(six(cmpk(i)),iext,elo,ehi,bp,nbp,edep)
      enddo
   endif
   return
   end subroutine gasbk

   subroutine gasb1(t,iext,elo,ehi,bp,nbp,edep)
   !-------------------------------------------------------------------
   ! Candidate nodes from the yield table t (TAB1), as the tape can
   ! hold them: its energies from the first one where the yield
   ! changes; the lower side of every step (repeated energy, histogram
   ! law); and, when the yield is zero outside the table (iext=0), the
   ! lower side of a first yield different from zero and the two sides
   ! of the end of a last one (terpa holds it up to shade times the
   ! last energy).  A table that is constant gives none.  Only the
   ! energies above elo (last node where the cross section of the
   ! reaction is zero) and up to ehi are taken.  edep returns the
   ! lowest energy from which a yield changes with the energy where
   ! the cross section is not zero.
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::iext,nbp
   real(kr)::t(*),elo,ehi,edep
   real(kr),dimension(:),allocatable::bp
   ! internals
   integer::nr,np,j0,j,jv,i,law
   real(kr)::x,y,xl,yl,x1,y1,xn,yn,xs,p
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::zero=0

   nr=nint(t(5))
   np=nint(t(6))
   if (np.lt.1) return
   j0=6+2*nr
   x1=t(j0+1)
   y1=t(j0+2)
   xn=t(j0+2*np-1)
   yn=t(j0+2*np)
   jv=0
   if (iext.eq.0.and.y1.ne.zero) then
      ! step from zero at the first energy
      jv=1
      p=eshd(eprn(x1),-1)
      call addbp(p,elo,ehi,bp,nbp)
   else
      do j=1,np-1
         if (t(j0+2*j+2).ne.t(j0+2*j).or.&
           t(j0+2*j+1).eq.t(j0+2*j-1)) then
            jv=j
            exit
         endif
      enddo
   endif
   if (jv.gt.0) then
      edep=min(edep,max(t(j0+2*jv-1),elo))
      xl=0
      yl=0
      do j=jv,np
         x=t(j0+2*j-1)
         y=t(j0+2*j)
         call addbp(eprn(x),elo,ehi,bp,nbp)
         if (j.gt.jv) then
            ! law of the interval that ends at this point
            law=2
            do i=1,nr
               if (nint(t(5+2*i)).ge.j) then
                  law=nint(t(6+2*i))
                  exit
               endif
            enddo
            if (x.eq.xl.or.(law.eq.1.and.y.ne.yl))&
              call addbp(eshd(eprn(x),-1),elo,ehi,bp,nbp)
         endif
         xl=x
         yl=y
      enddo
   endif
   if (iext.eq.0.and.yn.ne.zero) then
      xs=shade*xn
      p=eprn(xs)
      if (p.ge.xs) then
         call addbp(eshd(p,-1),elo,ehi,bp,nbp)
         call addbp(p,elo,ehi,bp,nbp)
      else
         call addbp(p,elo,ehi,bp,nbp)
         call addbp(eshd(p,1),elo,ehi,bp,nbp)
      endif
   endif
   return
   end subroutine gasb1

   subroutine gasg2(egas,kgas,kdo,sgas,ngas,bp,nbp,edep,nnew)
   !-------------------------------------------------------------------
   ! Grid of the second pass of the common grid option: the nodes of
   ! the first pass (kgas=0; 4 lower side of a repeated energy of the
   ! tape), the candidate nodes bp that are not nodes of the tape
   ! (kgas=1) and the middle of every interval that ends above edep
   ! (kgas=2).  A candidate between two nodes of the tape closer than
   ! wstep is not taken (the tape has the two sides of that step
   ! already), nor one that the tape would print as one of its nodes,
   ! and the two sides of a step get no middle point.
   ! The nodes of the first pass keep their values (kdo=0); the nnew
   ! new ones are set to zero and marked to be computed (kdo=1).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::ngas,nbp,nnew
   integer,dimension(:),allocatable::kgas,kdo
   real(kr),dimension(:),allocatable::egas,bp
   real(kr),dimension(:,:),allocatable::sgas
   real(kr)::edep
   ! internals
   integer::i,j,nv,k
   integer,dimension(:),allocatable::ktmp,k2,itmp,i2
   real(kr),dimension(:),allocatable::etmp,e2
   real(kr),dimension(:,:),allocatable::s2
   real(kr)::u,w,b
   real(kr),parameter::eps=1.e-10_kr
   real(kr),parameter::wstep=2.e-6_kr

   if (nbp.gt.1) call shsort(bp,nbp)
   allocate(etmp(ngas+nbp+1))
   allocate(ktmp(ngas+nbp+1))
   allocate(itmp(ngas+nbp+1))
   nv=0
   j=1
   do i=1,ngas
      w=egas(i)
      if (i.gt.1) then
         u=egas(i-1)
         do while (j.le.nbp)
            b=bp(j)
            if (b.ge.w*(1-eps).or.b.eq.eprn(w)) exit
            if (b.gt.u*(1+eps).and.b.ne.eprn(u).and.&
              w.gt.u*(1+wstep)) then
               if (b.gt.etmp(nv)*(1+eps)) then
                  nv=nv+1
                  etmp(nv)=b
                  ktmp(nv)=1
                  itmp(nv)=0
               endif
            endif
            j=j+1
         enddo
      endif
      nv=nv+1
      etmp(nv)=w
      ktmp(nv)=kgas(i)
      itmp(nv)=i
      do while (j.le.nbp)
         if (bp(j).gt.w*(1+eps)) exit
         j=j+1
      enddo
   enddo
   allocate(e2(2*nv))
   allocate(k2(2*nv))
   allocate(i2(2*nv))
   k=0
   do i=1,nv
      if (i.gt.1) then
         u=etmp(i-1)
         w=etmp(i)
         if (w.gt.edep.and.w.gt.u*(1+wstep)) then
            k=k+1
            e2(k)=(u+w)/2
            k2(k)=2
            i2(k)=0
         endif
      endif
      k=k+1
      e2(k)=etmp(i)
      k2(k)=ktmp(i)
      i2(k)=itmp(i)
   enddo
   allocate(s2(5,k))
   nnew=0
   do i=1,k
      if (i2(i).gt.0) then
         s2(:,i)=sgas(:,i2(i))
      else
         s2(:,i)=0
         nnew=nnew+1
      endif
   enddo
   deallocate(egas)
   deallocate(kgas)
   deallocate(kdo)
   deallocate(sgas)
   allocate(egas(k))
   allocate(kgas(k))
   allocate(kdo(k))
   egas(1:k)=e2(1:k)
   kgas(1:k)=k2(1:k)
   do i=1,k
      kdo(i)=0
      if (i2(i).eq.0) kdo(i)=1
   enddo
   call move_alloc(s2,sgas)
   ngas=k
   deallocate(etmp)
   deallocate(ktmp)
   deallocate(itmp)
   deallocate(e2)
   deallocate(k2)
   deallocate(i2)
   return
   end subroutine gasg2

   subroutine gasg3(egas,kgas,kdo,sgas,ngas,ndep,tolgr,nnew)
   !-------------------------------------------------------------------
   ! Final grid of the common grid option, from the values of the
   ! second pass.  In an interval (u,w) with a middle point the gas
   ! production of every section is the parabola through its three
   ! values (cross sections and yields are linear there).  The
   ! interval is halved, at an energy that the tape can hold (kgas=3),
   ! while in some section with energy-dependent yields (ndep=1) the
   ! straight line between the ends of a part is off the parabola at
   ! its middle by more than tolgr times the larger of the value and
   ! 1e-6 of the largest value of the section at and above u.  Parts
   ! narrower than wstep are not divided.  The middle points are
   ! removed; the other nodes keep their values (kdo=0) and the nnew
   ! new ones are set to zero and marked to be computed (kdo=1).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::ngas,ndep(5),nnew
   integer,dimension(:),allocatable::kgas,kdo
   real(kr),dimension(:),allocatable::egas
   real(kr),dimension(:,:),allocatable::sgas
   real(kr)::tolgr
   ! internals
   integer::i,j,jg,k,ns,id,nin,nv
   integer,parameter::maxd=40
   integer::sd(100)
   real(kr)::sa(100),sb(100)
   real(kr)::u,w,a1,b1,c,cr,fa,fb,fc
   real(kr)::su(5),sw(5),dev(5),flr(5)
   integer,dimension(:),allocatable::k3,i3
   real(kr),dimension(:),allocatable::e3,ein
   real(kr),dimension(:,:),allocatable::sfx,s3
   logical::bad
   real(kr),parameter::fflo=1.e-6_kr
   real(kr),parameter::tiny=1.e-10_kr
   real(kr),parameter::wstep=2.e-6_kr

   !--largest value of each section at and above every point
   allocate(sfx(5,ngas+1))
   sfx(:,ngas+1)=0
   do i=ngas,1,-1
      do jg=1,5
         sfx(jg,i)=max(abs(sgas(jg,i)),sfx(jg,i+1))
      enddo
   enddo
   allocate(e3(2*ngas+1000))
   allocate(k3(2*ngas+1000))
   allocate(i3(2*ngas+1000))
   allocate(ein(1000))
   nv=1
   e3(1)=egas(1)
   k3(1)=kgas(1)
   i3(1)=1
   nnew=0
   i=1
   do while (i.lt.ngas)
      j=i+1
      nin=0
      if (kgas(j).eq.2.and.j.lt.ngas) then
         u=egas(i)
         w=egas(j+1)
         do jg=1,5
            su(jg)=sgas(jg,i)
            sw(jg)=sgas(jg,j+1)
            dev(jg)=sgas(jg,j)-(su(jg)+sw(jg))/2
            flr(jg)=fflo*sfx(jg,i)
         enddo
         ns=1
         sa(1)=u
         sb(1)=w
         sd(1)=0
         do while (ns.gt.0)
            a1=sa(ns)
            b1=sb(ns)
            id=sd(ns)
            ns=ns-1
            if (id.ge.maxd.or.b1.le.a1*(1+wstep)) cycle
            c=(a1+b1)/2
            bad=.false.
            do jg=1,5
               if (ndep(jg).eq.0) cycle
               fa=gasq(a1,u,w,su(jg),sw(jg),dev(jg))
               fb=gasq(b1,u,w,su(jg),sw(jg),dev(jg))
               fc=gasq(c,u,w,su(jg),sw(jg),dev(jg))
               if (abs(fc-(fa+fb)/2).gt.&
                 tolgr*max(abs(fc),flr(jg))) bad=.true.
            enddo
            if (.not.bad) cycle
            cr=eprn(c)
            if (cr.le.a1*(1+tiny).or.cr.ge.b1*(1-tiny)) cycle
            if (nin.ge.size(ein)) call growr(ein)
            nin=nin+1
            ein(nin)=cr
            ns=ns+1
            sa(ns)=cr
            sb(ns)=b1
            sd(ns)=id+1
            ns=ns+1
            sa(ns)=a1
            sb(ns)=cr
            sd(ns)=id+1
         enddo
         if (nin.gt.1) call shsort(ein,nin)
         i=j+1
      else
         i=j
         if (kgas(j).eq.2) cycle
      endif
      if (nv+nin+1.gt.size(e3)) then
         call growr(e3,nin)
         call growi(k3,nin)
         call growi(i3,nin)
      endif
      do k=1,nin
         nv=nv+1
         e3(nv)=ein(k)
         k3(nv)=3
         i3(nv)=0
         nnew=nnew+1
      enddo
      nv=nv+1
      e3(nv)=egas(i)
      k3(nv)=kgas(i)
      i3(nv)=i
   enddo
   allocate(s3(5,nv))
   do i=1,nv
      if (i3(i).gt.0) then
         s3(:,i)=sgas(:,i3(i))
      else
         s3(:,i)=0
      endif
   enddo
   deallocate(egas)
   deallocate(kgas)
   deallocate(kdo)
   deallocate(sgas)
   allocate(egas(nv))
   allocate(kgas(nv))
   allocate(kdo(nv))
   egas(1:nv)=e3(1:nv)
   kgas(1:nv)=k3(1:nv)
   do i=1,nv
      kdo(i)=0
      if (i3(i).eq.0) kdo(i)=1
   enddo
   call move_alloc(s3,sgas)
   ngas=nv
   deallocate(e3)
   deallocate(k3)
   deallocate(i3)
   deallocate(ein)
   deallocate(sfx)
   return
   end subroutine gasg3

   real(kr) function gasq(x,u,w,su,sw,dev)
   !-------------------------------------------------------------------
   ! Parabola through (u,su), ((u+w)/2,(su+sw)/2+dev) and (w,sw).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr)::x,u,w,su,sw,dev

   gasq=su+(sw-su)*(x-u)/(w-u)+4*dev*(x-u)*(w-x)/(w-u)**2
   return
   end function gasq

   subroutine growr(x,nmore)
   !-------------------------------------------------------------------
   ! Double the size of the real array x (at least nmore more words).
   ! (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   real(kr),dimension(:),allocatable::x
   integer,optional::nmore
   ! internals
   integer::n,m
   real(kr),dimension(:),allocatable::t

   n=size(x)
   m=2*n
   if (present(nmore)) m=2*n+2*nmore+1000
   allocate(t(m))
   t(1:n)=x(1:n)
   call move_alloc(t,x)
   return
   end subroutine growr

   subroutine growi(k,nmore)
   !-------------------------------------------------------------------
   ! Double the size of the integer array k (at least nmore more
   ! words).  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   ! externals
   integer,dimension(:),allocatable::k
   integer::nmore
   ! internals
   integer::n
   integer,dimension(:),allocatable::t

   n=size(k)
   allocate(t(2*n+2*nmore+1000))
   t(1:n)=k(1:n)
   call move_alloc(t,k)
   return
   end subroutine growi

   subroutine ggrid(nsg,nou,ea,na,nyl,nbs,itemp)
   !-------------------------------------------------------------------
   ! Copy the material written on the scratch tape nsg to the output
   ! tape with all its sections of Files 3, 10, 13 and 23 (the files
   ! that reconr writes on its union grid) on the common grid: the
   ! nodes ea(1:na) that gaspr added to the grid of the input tape
   ! are added to every section inside its range, with the lin-lin
   ! value (the function is the same); mt203-207 have them already.
   ! The thermal sections (mt221-250) and the sections that are not
   ! lin-lin are copied as they are.  The dictionary of File 1 is
   ! corrected.  As hgrid of heatr.  nyl and nbs (energies of the
   ! yield tables and nodes of the tolerance among the nodes added)
   ! are only printed.  (DLA, IAEA, 25 Dec 2026)
   !-------------------------------------------------------------------
   use mainio ! provides nsyso
   use util ! provides repoz,error
   use endf ! provides endf routines and variables
   ! externals
   integer::nsg,nou,na,nyl,nbs,itemp
   real(kr)::ea(*)
   ! internals
   integer::nb,nw,i,j,n3,npo,ncs,mt,nx,inow,nwd,idict,ia,mfi,mti
   integer::ng,npa,ntb,k,nc1,mfs,n1013
   integer,parameter::n3max=1200
   integer::mt3(n3max),nc3(n3max),mf3s(n3max)
   real(kr),dimension(:),allocatable::a
   integer,parameter::nwa=1000000

   allocate(a(nwa))

   !--first pass: size of the sections of Files 3, 10 and 13
   call repoz(nsg)
   n3=0
   npa=0
   n1013=0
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
            if (mt.ge.203.and.mt.le.207) ng=0
         endif
         call regr3(nsg,0,1,ea,ng,npo,ncs)
         n3=n3+1
         if (n3.gt.n3max) call error('ggrid',&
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
         if (n3.gt.n3max) call error('ggrid',&
           'too many sections in Files 3, 10 and 13',' ')
         mt3(n3)=mt
         nc3(n3)=ncs
         mf3s(n3)=mfs
         n1013=n1013+1
      else
         call tosend(nsg,0,0,a)
      endif
   enddo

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
      if (inow+npage+50.gt.nwa) call error('ggrid',&
        'storage exceeded',' ')
      call moreio(nsg,0,0,a(inow),nb,nw)
      inow=inow+nw
   enddo
   idict=inow
   if (idict+6*nx+50.gt.nwa) call error('ggrid',&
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
            if (mt.ge.203.and.mt.le.207) ng=0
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
   if (itemp.eq.1) write(nsyso,'(/&
     &'' common grid: nodes added to the tape . '',i10/&
     &''   energies of the yield tables ....... '',i10/&
     &''   nodes of the tolerance ............. '',i10/&
     &''   points of the total cross section .. '',i10/&
     &''   sections of files 10 and 13 ........ '',i10)')&
     na,nyl,nbs,npa,n1013
   deallocate(a)
   return
   end subroutine ggrid

   subroutine shsort(x,n)
   !-------------------------------------------------------------------
   ! Shell sort of x(1:n) in ascending order.  (DLA, IAEA, Oct 2026)
   !-------------------------------------------------------------------
   ! externals
   integer::n
   real(kr)::x(*)
   ! internals
   integer::i,j,inc
   real(kr)::v

   inc=1
   do while (inc.le.n/9)
      inc=3*inc+1
   enddo
   do while (inc.gt.0)
      do i=inc+1,n
         v=x(i)
         j=i
         do while (j.gt.inc)
            if (x(j-inc).le.v) exit
            x(j)=x(j-inc)
            j=j-inc
         enddo
         x(j)=v
      enddo
      inc=inc/3
   enddo
   return
   end subroutine shsort

end module gaspm
