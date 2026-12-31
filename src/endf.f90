module endf
   ! Routines for handling ENDF formats.
   use locale
   implicit none
   private

   !--Public routines
   public contio,listio,tab1io,tab2io,moreio
   public tpidio,hdatio,dictio,intgio
   public tosend,tofend,tomend,totend
   public asend,afend,amend,atend
   public skip6,findf
   public terp1,terpa,intega
   public gety1,gety2
   public gral
   ! integral of a tabulated angular distribution (DLA, IAEA, 20 Dec 2026)
   public tabmu
   public a11
   ! threshold placeholders of the spectra (DLA, IAEA, 21 Dec 2026)
   public mrkchn
   public regr3
   public yldnod
   public fndtmp,skipmt
   public thrinl,terpgx
   public sumbkg,pndtot
   ! sections of a material read on the tape (DLA, IAEA, 31 Dec 2026)
   public rdsect,secdic
   ! lowest energy of an unresolved table with a competitive width above
   ! zero below the inelastic threshold (terpgx); zero: none
   ! (DLA, IAEA, 28 Dec 2026)
   real(kr),public::egxlow=0

   !--Public variables
   integer,public::npage=306
   integer,public::iverf=-1
   real(kr),public::c1h,c2h
   integer,public::l1h,l2h,n1h,n2h,math,mfh,mth,nsh,nsp,nsc
   real(kr),public::thr6

   !--Private global variables
   integer::nah
   real(kr)::ah(6)
   integer::ihol
   character(4)::hol(17)
   real(kr)::rhol(17)
   equivalence(hol(1),rhol(1))
   integer::nr
   integer::nbt(20),jnt(20)

contains

   subroutine contio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF coded and blocked binary tapes.
   ! Read, write, and/or convert one control record.
   ! Positive units are coded, negative ones are blocked binary.
   ! If any unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr,i
   character(11)::field(2)

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,6)
   else if (nin.gt.0) then
      read(nin,'(6e11.0,i4,i2,i3,i5)') (a(i),i=1,6),math,mfh,mth,nsp
   endif

   !--output
   nb=0
   nw=6
   c1h=a(1)
   c2h=a(2)
   l1h=nint(a(3))
   l2h=nint(a(4))
   n1h=nint(a(5))
   n2h=nint(a(6))
   a(3)=l1h
   a(4)=l2h
   a(5)=n1h
   a(6)=n2h
   if (nout.eq.0.and.nscr.eq.0) return
   inout=iabs(nout)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,6)
      inout=0
   endif
   inscr=iabs(nscr)
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,6)
      inscr=0
   endif
   if (nout.le.0.and.nscr.le.0) return

   !--special path to write blanks on *end* cards
   if (math.eq.-1) call atend(inout,inscr)
   if (math.eq.-1) return
   if (math.eq.0) call amend(inout,inscr)
   if (math.eq.0) return
   if (mfh.eq.0) call afend(inout,inscr)
   if (mfh.eq.0) return
   if (mth.eq.0) call asend(inout,inscr)
   if (mth.eq.0) return

   !--format the output
   call a11(c1h,field(1))
   call a11(c2h,field(2))
   if (nscr.gt.0) then
      write(nscr,'(2a11,4i11,i4,i2,i3,i5)') field(1),field(2),&
        l1h,l2h,n1h,n2h,math,mfh,mth,nsc
      nsc=nsc+1
      if (nsc.gt.99999) nsc=1
   endif
   if (nout.gt.0) then
      write(nout,'(2a11,4i11,i4,i2,i3,i5)') field(1),field(2),&
        l1h,l2h,n1h,n2h,math,mfh,mth,nsh
      nsh=nsh+1
      if (nsh.gt.99999) nsh=1
   endif
   return
   end subroutine contio

   subroutine listio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF coded and blocked binary tapes.
   ! Read, write, and/or convert the first page or record of a
   ! LIST structure.  If any unit is zero, it is not used.
   ! Positive units are coded, negative ones are blocked binary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::i,j,k,l,iend
   integer::nbx,nwx

   ihol=0

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      c1h=a(1)
      c2h=a(2)
      l1h=nint(a(3))
      l2h=nint(a(4))
      n1h=nint(a(5))
      n2h=nint(a(6))
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
   else if (nin.gt.0) then
      call contio(nin,0,0,a,nb,nw)
      nb=6+n1h
      iend=npage
      if (n1h.lt.npage) iend=n1h
      nw=iend+nw
      k=6
      do i=1,iend,6
         call lineio(nin,0,0)
         l=n1h-k+6
         if (l.ne.0) then
            if (l.gt.6) l=6
            do j=1,l
               k=k+1
               a(k)=ah(j)
            enddo
         endif
      enddo
      a(1)=c1h
      a(2)=c2h
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
   endif

   !--output
   n1h=nint(a(5))
   if (nin.eq.0.and.n1h.le.npage) nw=6+n1h
   if (nin.eq.0.and.n1h.gt.npage) nw=6+npage
   nb=6+n1h-nw
   if (nout.eq.0.and.nscr.eq.0) return
   c1h=a(1)
   c2h=a(2)
   l1h=nint(a(3))
   l2h=nint(a(4))
   n2h=nint(a(6))
   inout=iabs(nout)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inout=0
   endif
   inscr=iabs(nscr)
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inscr=0
   endif
   call contio(0,inout,inscr,a,nbx,nwx)
   k=6
   iend=nw-6
   do i=1,iend,6
      l=iend-k+6
      if (l.ne.0) then
         if (l.gt.6) l=6
         do j=1,l
            k=k+1
            ah(j)=a(k)
         enddo
         nah=l
         call lineio(0,inout,inscr)
      endif
   enddo
   return
   end subroutine listio

   subroutine tab1io(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and blocked binary tapes.
   ! Read, write, and/or convert the first page or record of a
   ! TAB1 structure.  If any unit is zero, it is not used.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   character(len=60)::strng
   integer::inin,inout,inscr
   integer::i,j,k,l,m,lim,kp1,nbx,nwx

   ihol=0

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin)math,mfh,mth,nb,nw,(a(i),i=1,nw)
      c1h=a(1)
      c2h=a(2)
      l1h=nint(a(3))
      l2h=nint(a(4))
      n1h=nint(a(5))
      n2h=nint(a(6))
      if (n1h.le.0) then
         write(strng,'(" illegal TAB1, nr<=0 for mf/mt = ",i2,"/",i3)')&
                      mfh,mth
         call error('endf',strng,'')
      endif
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
      do i=1,n1h
         nbt(i)=nint(a(2*i+5))
         jnt(i)=nint(a(2*i+6))
      enddo
   else if (nin.gt.0) then
      call contio(nin,0,0,a,nb,nw)
      if (n1h.le.0) then
         write(strng,'(" illegal TAB1, nr<=0 for mf/mt = ",i2,"/",i3)')&
                      mfh,mth
         call error('endf',strng,'')
      endif
      nb=6+2*n1h+2*n2h
      call tablio(nin,0,0)
      k=6
      do i=1,nr
         k=k+1
         a(k)=nbt(i)
         k=k+1
         a(k)=jnt(i)
      enddo
      lim=npage
      if ((2*n2h).lt.npage) lim=2*n2h
      j=0
      do i=1,lim,6
         call lineio(nin,0,0)
         l=6
         if ((j+6).gt.lim) l=lim-j
         do m=1,l
            j=j+1
            a(k+j)=ah(m)
         enddo
      enddo
      a(1)=c1h
      a(2)=c2h
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
      nw=k+j
   endif
   if (nin.ne.0) then
      if (nbt(n1h).ne.n2h) then
         write(strng,'(" illegal TAB1, nbt(nr)/=np for mf/mt = ",&
                     &i2,"/",i3)')mfh,mth
         call error('endf',strng,'')
      endif
   endif

   !--output
   n1h=nint(a(5))
   n2h=nint(a(6))
   if (nin.eq.0.and.2*n2h.le.npage) nw=6+2*n1h+2*n2h
   if (nin.eq.0.and.2*n2h.gt.npage) nw=6+2*n1h+npage
   nb=6+2*n1h+2*n2h-nw
   if (nout.eq.0.and.nscr.eq.0) return
   c1h=a(1)
   c2h=a(2)
   l1h=nint(a(3))
   l2h=nint(a(4))
   do i=1,n1h
      nbt(i)=nint(a(2*i+5))
      jnt(i)=nint(a(2*i+6))
   enddo
   inout=iabs(nout)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inout=0
   endif
   inscr=iabs(nscr)
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inscr=0
   endif
   if (nout.le.0.and.nscr.le.0) return
   call contio(0,inout,inscr,a,nbx,nwx)
   do i=1,n1h
      nbt(i)=nint(a(2*i+5))
      jnt(i)=nint(a(2*i+6))
   enddo
   nr=n1h
   call tablio(0,inout,inscr)
   k=6+2*nr
   kp1=k+1
   do i=kp1,nw,6
      l=6
      if ((k+6).gt.nw) l=nw-k
      do j=1,l
         k=k+1
         ah(j)=a(k)
      enddo
      nah=l
      call lineio(0,inout,inscr)
   enddo
   return
   end subroutine tab1io

   subroutine tab2io(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and blocked binary tapes.
   ! Read, write, and/or convert a TAB2 structure.
   ! If any unit is zero, it is not used.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::i,k,nbx,nwx

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      c1h=a(1)
      c2h=a(2)
      l1h=nint(a(3))
      l2h=nint(a(4))
      n1h=nint(a(5))
      n2h=nint(a(6))
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
   else if (nin.gt.0) then
      call contio(nin,0,0,a,nb,nw)
      call tablio(nin,0,0)
      a(1)=c1h
      a(2)=c2h
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h
      a(6)=n2h
      k=6
      do i=1,n1h
         k=k+1
         a(k)=nbt(i)
         k=k+1
         a(k)=jnt(i)
      enddo
      nw=nw+2*n1h
   endif

   !--output
   nb=0
   if (nout.eq.0.and.nscr.eq.0) return
   c1h=a(1)
   c2h=a(2)
   l1h=nint(a(3))
   l2h=nint(a(4))
   n1h=nint(a(5))
   n2h=nint(a(6))
   do i=1,n1h
      nbt(i)=nint(a(2*i+5))
      jnt(i)=nint(a(2*i+6))
   enddo
   inout=iabs(nout)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inout=0
   endif
   inscr=iabs(nscr)
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inscr=0
   endif
   if (nout.le.0.and.nscr.le.0) return
   call contio(0,inout,inscr,a,nbx,nwx)
   do i=1,n1h
      nbt(i)=nint(a(2*i+5))
      jnt(i)=nint(a(2*i+6))
   enddo
   nr=n1h
   call tablio(0,inout,inscr)
   return
   end subroutine tab2io

   subroutine moreio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and blocked binary tapes.
   ! Read, write, and/or convert the next page or record from a
   ! TAB1 or LIST structure.  If any unit is zero, it is not used.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::i,j,k,l

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,nw)
   else if (nin.gt.0) then
      nw=nb
      if (nw.gt.npage) nw=npage
      nb=nb-nw
      k=0
      if (ihol.ne.1) then
         ! normal data
         do i=1,nw,6
            call lineio(nin,0,0)
            l=6
            if ((k+6).gt.nw) l=nw-k
            do j=1,l
               k=k+1
               a(k)=ah(j)
            enddo
         enddo
      else
         ! hollerith descriptive data
         do i=1,nw,17
            call hollio(nin,0,0)
            do j=1,17
               k=k+1
               a(k)=rhol(j)
            enddo
         enddo
      endif
   endif

   !--output
   inout=iabs(nout)
   inscr=iabs(nscr)
   if (nin.eq.0) nw=nb
   if (nw.gt.npage) nw=npage
   if (nin.eq.0) nb=nb-nw
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inout=0
   endif
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inscr=0
   endif
   if (nout.le.0.and.nscr.le.0) return
   if (ihol.ne.1) then
      ! normal data
      k=0
      do i=1,nw,6
         l=6
         if ((l+k).gt.nw) l=nw-k
         do j=1,l
            k=k+1
            ah(j)=a(k)
         enddo
         nah=l
         call lineio(0,inout,inscr)
      enddo
   else
      ! hollerith descriptive data
      k=0
      do i=1,nw,17
         do j=1,17
            k=k+1
            rhol(j)=a(k)
         enddo
         call hollio(0,inout,inscr)
      enddo
   endif
   return
   end subroutine moreio

   subroutine tpidio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and binary tapes.  Read, write,
   ! and/or convert the tape identification record to/from a.  If any
   ! unit is zero, it is not used.  Positive units are bcd, and
   ! negative units are binary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   real(kr)::rb(17)
   character(4)::hb(17)
   equivalence (rb(1),hb(1))
   integer::inin,inout,inscr,i

   !--input.
   ! modified (IAEA, D. Lopez Aldama, dlopezaldama@gmail.com)
   inin=iabs(nin)
   if (inin.ne.0) rewind inin
   if (nin.lt.0) then
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,17)
   else if (nin.gt.0) then
      read(nin,'(16a4,a2,i4,i2,i3,i5)') (hb(i),i=1,17),math,mfh,mth
      nw=17
      do i=1,17
         a(i)=rb(i)
      enddo
   endif

   !--output
   nb=0
   inout=iabs(nout)
   inscr=iabs(nscr)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,17)
   endif
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,17)
   endif
   if (nout.le.0.and.nscr.le.0) return
   if (nout.gt.0) then
      do i=1,17
         rb(i)=a(i)
      enddo
      write(nout,'(16a4,a2,i4,i2,i3,i5)') (hb(i),i=1,17),math,mfh,mth,nsh
      nsh=nsh+1
   endif
   if (nscr.gt.0) then
      do i=1,17
         rb(i)=a(i)
      enddo
      write(nscr,'(16a4,a2,i4,i2,i3,i5)') (hb(i),i=1,17),math,mfh,mth,nsc
      nsc=nsc+1
   endif
   return
   end subroutine tpidio

   subroutine hdatio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and binary tapes.  Read, write,
   ! and/or convert the Hollerith descriptive data to/from a.
   ! If any unit is zero, it is not used.  Positive units are bcd,
   ! and negative units are binary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::i,j,k,iend
   integer::ncds,nbx,nwx

   ihol=1

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      c1h=a(1)
      c2h=a(2)
      l1h=nint(a(3))
      l2h=nint(a(4))
      n1h=nint(a(5))/17
      n2h=nint(a(6))
      a(3)=l1h
      a(4)=l2h
      a(5)=n1h*17
      a(6)=n2h
   else if (nin.gt.0) then
      call contio(nin,0,0,a,nb,nw)
      a(5)=a(5)*17
      nb=6+nint(a(5))
      iend=nint(a(5))
      if (iend.gt.npage) iend=npage
      k=6
      do i=1,iend,17
         call hollio(nin,0,0)
         do j=1,17
            k=k+1
            a(k)=rhol(j)
         enddo
      enddo
      nw=k
   endif

   !--output
   n1h=nint(a(5))/17
   if (nin.eq.0.and.a(5).le.npage) nw=6+nint(a(5))
   if (nin.eq.0.and.a(5).gt.npage) nw=6+npage
   nb=6+nint(a(5))-nw
   inout=iabs(nout)
   inscr=iabs(nscr)
   a(5)=n1h*17
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inout=0
   endif
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(i),i=1,nw)
      inscr=0
   endif
   if (nout.le.0.and.nscr.le.0) return
   a(5)=n1h
   ncds=(nw-6)/17
   call contio(0,inout,inscr,a,nbx,nwx)
   j=6
   do i=1,ncds
      do k=1,17
         j=j+1
         rhol(k)=a(j)
      enddo
      call hollio(0,inout,inscr)
   enddo
   return
   end subroutine hdatio

   subroutine dictio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd and binary tapes.  Read, write,
   ! and/or convert the material dictionary to/from a.  Any unit
   ! which is zero is not used.  Positive units are bcd and
   ! negative units are binary.  On entry, nw is the number of records
   ! in the dictionary.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::nx,i,j,k,n
   nx=nw

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      k=0
      do j=1,nx
         read(inin) math,mfh,mth,nb,nw,(a(i+k),i=1,6)
         k=k+6
      enddo
      nw=k
   else if (nin.gt.0) then
      k=0
      do j=1,nx
         read(nin,'(6e11.0,i4,i2,i3,i5)')&
           (a(i+k),i=1,6),math,mfh,mth,nsp
         k=k+6
      enddo
      nw=k
   endif

   !--output
   nb=0
   if (nout.eq.0.and.nscr.eq.0) return
   inout=iabs(nout)
   inscr=iabs(nscr)
   n=6
   k=0
   do j=1,nx
      l1h=nint(a(k+3))
      l2h=nint(a(k+4))
      n1h=nint(a(k+5))
      n2h=nint(a(k+6))
      a(k+3)=l1h
      a(k+4)=l2h
      a(k+5)=n1h
      a(k+6)=n2h
      if (nout.lt.0) then
         write(inout) math,mfh,mth,nb,n,(a(i+k),i=1,n)
      endif
      if (nout.gt.0) then
         write(nout,'(22x,4i11,i4,i2,i3,i5)')&
           l1h,l2h,n1h,n2h,math,mfh,mth,nsh
         nsh=nsh+1
         if (nsh.gt.99999) nsh=1
      endif
      if (nscr.lt.0) then
         write(inscr) math,mfh,mth,nb,n,(a(i+k),i=1,n)
      endif
      if (nscr.gt.0) then
         write(nscr,'(22x,4i11,i4,i2,i3,i5)')&
           l1h,l2h,n1h,n2h,math,mfh,mth,nsc
         nsc=nsc+1
         if (nsc.gt.99999) nsc=1
      endif
      k=k+6
   enddo
   nw=k
   return
   end subroutine dictio

   subroutine rdsect(nin,mata,nx,mf1,mf2,mfd,mtd,ncd,nsd)
   !--------------------------------------------------------------------
   ! List of the sections of files mf1 to mf2 of material mata, read on
   ! the tape: mfd, mtd, ncd (number of cards), nsd sections (without
   ! mf1/mt451); the arrays grow with the sections found.
   ! The directory of mf1/mt451 was used before.  Reconr: the sections
   ! that are not in it wrote beyond the arrays of the new directory
   ! (stop without a message), and were not taken for the redundant
   ! reactions; a small number of cards of mf2 made the storage of the
   ! resonances too small (JEFF-4.0 Rh-103: 512 cards of mf2 in the
   ! directory, 806 on the tape).  Acer and gaspr lost photons and
   ! particles without a message.  Now the directory (nx entries
   ! announced) is only compared with the tape, with a message.
   ! Used by reconr, heatr, gaspr and acer.
   ! The tape is left at any place of the material.
   ! (DLA, IAEA, 31 Dec 2026)
   !--------------------------------------------------------------------
   use util   ! provides repoz,mess
   use mainio ! provides nsyso
   ! externals
   integer::nin,mata,nx,mf1,mf2,nsd
   integer,dimension(:),allocatable::mfd,mtd,ncd
   ! internals
   integer::inin,ios,i,j,n,ndir,mfl,mtl,nb,nw,nmis,nabs,l(4)
   real(kr)::a(npage+50)
   integer,dimension(:),allocatable::mdf,mdt
   character(66)::card66
   character(60)::strng1,strng2

   if (allocated(mfd)) deallocate(mfd)
   if (allocated(mtd)) deallocate(mtd)
   if (allocated(ncd)) deallocate(ncd)
   allocate(mfd(1000))
   allocate(mtd(1000))
   allocate(ncd(1000))
   allocate(mdf(1000))
   allocate(mdt(1000))
   nsd=0
   ndir=0
   mfl=0
   mtl=0
   inin=iabs(nin)
   call repoz(nin)
   call findf(mata,1,451,nin)

   !--loop over the cards or records of the material
   do
      l=0
      if (nin.gt.0) then
         read(inin,'(a66,i4,i2,i3)',iostat=ios) card66,math,mfh,mth
      else
         read(inin,iostat=ios) math,mfh,mth,nb,nw
      endif
      if (ios.ne.0) exit
      if (math.ne.mata.or.mfh.gt.mf2) exit
      if (mfh.eq.0.or.mth.eq.0) then
         mfl=0
         mtl=0
         cycle
      endif

      !--directory: the last cards of mt451, with c1=c2=0 and a file and
      !--a reaction; it starts with 1/451 (cards of an old directory
      !--can be left at the end of the text: FENDL-3.2d W-182)
      if (mfh.eq.1.and.mth.eq.451) then
         if (nin.gt.0) then
            ios=1
            if (verify(card66(1:22),' 0.+-').eq.0)&
              read(card66(23:66),'(4i11)',iostat=ios) l
            if (ios.ne.0) l=0
         else
            if (nw.eq.6) then
               backspace(inin)
               read(inin) math,mfh,mth,nb,nw,(a(i),i=1,nw)
               if (a(1).eq.0.and.a(2).eq.0.and.&
                 all(abs(a(3:6)).lt.1.e9_kr)) l=nint(a(3:6))
            endif
         endif
         if (l(1).lt.1.or.l(1).gt.99.or.l(2).lt.1.or.l(2).gt.999) then
            ndir=0
            cycle
         endif
         if (l(1).eq.1.and.l(2).eq.451) ndir=0
         if (ndir.eq.size(mdf)) then
            call grow(mdf)
            call grow(mdt)
         endif
         ndir=ndir+1
         mdf(ndir)=l(1)
         mdt(ndir)=l(2)
         cycle
      endif
      if (mfh.lt.mf1) cycle

      !--sections
      if (mfh.ne.mfl.or.mth.ne.mtl) then
         if (nsd.eq.size(mfd)) then
            call grow(mfd)
            call grow(mtd)
            call grow(ncd)
         endif
         nsd=nsd+1
         mfd(nsd)=mfh
         mtd(nsd)=mth
         ncd(nsd)=0
         mfl=mfh
         mtl=mth
      endif
      if (nin.gt.0) then
         ncd(nsd)=ncd(nsd)+1
      else
         ncd(nsd)=ncd(nsd)+(nw+5)/6+2
      endif
   enddo

   !--compare with the directory
   nmis=0
   strng2=' '
   do i=1,nsd
      if (any(mdf(1:ndir).eq.mfd(i).and.mdt(1:ndir).eq.mtd(i))) cycle
      nmis=nmis+1
      if (nmis.eq.1) write(nsyso,'(/'' sections of the tape that are'',&
        &'' not in the directory of mf1 (mf mt):'')')
      write(nsyso,'(i6,i4)') mfd(i),mtd(i)
   enddo
   nabs=0
   do i=1,ndir
      if (mdf(i).lt.mf1.or.mdf(i).gt.mf2) cycle
      if (mdf(i).eq.1.and.mdt(i).eq.451) cycle
      if (any(mfd(1:nsd).eq.mdf(i).and.mtd(1:nsd).eq.mdt(i))) cycle
      nabs=nabs+1
      if (nabs.eq.1) write(nsyso,'(/'' entries of the directory of'',&
        &'' mf1 without a section on the tape (mf mt):'')')
      write(nsyso,'(i6,i4)') mdf(i),mdt(i)
   enddo
   if (nmis.gt.0.or.nabs.gt.0) then
      write(strng1,'(''directory of mf1:'',i4,'' sections missing,'',&
        &i4,'' not on the tape'')') nmis,nabs
      call mess('rdsect',strng1,'the sections of the tape are used')
   endif
   if (nx.ne.ndir) then
      write(strng1,'(''directory of mf1:'',i5,'' entries, nxc ='',i5)')&
        ndir,nx
      call mess('rdsect',strng1,'nxc is not used')
   endif
   deallocate(mdf)
   deallocate(mdt)
   return

   contains

      subroutine grow(ia)
      !----------------------------------------------------------------
      ! Double the size of an integer array
      !----------------------------------------------------------------
      integer,dimension(:),allocatable::ia
      integer,dimension(:),allocatable::ib
      integer::m
      m=size(ia)
      allocate(ib(2*m))
      ib(1:m)=ia
      ib(m+1:2*m)=0
      call move_alloc(ib,ia)
      return
      end subroutine grow

   end subroutine rdsect

   subroutine secdic(nin,mata,nx,mf2,dict,nw)
   !--------------------------------------------------------------------
   ! List of the sections of files 1 to mf2 of material mata read on the
   ! tape (rdsect), in the form of the directory given by dictio: six
   ! words for each section (0, 0, mf, mt, cards, 0), nw words.  It
   ! replaces dictio where the sections of the evaluation are needed.
   ! The tape is left at mf1/mt451.  (DLA, IAEA, 31 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz
   ! externals
   integer::nin,mata,nx,mf2,nw
   real(kr),dimension(:),allocatable::dict
   ! internals
   integer::nsd,i
   integer,dimension(:),allocatable::mfd,mtd,ncd

   call rdsect(nin,mata,nx,1,mf2,mfd,mtd,ncd,nsd)
   nw=6*(nsd+1)
   if (allocated(dict)) deallocate(dict)
   allocate(dict(nw))
   dict=0
   dict(3)=1
   dict(4)=451
   do i=1,nsd
      dict(6*i+3)=mfd(i)
      dict(6*i+4)=mtd(i)
      dict(6*i+5)=ncd(i)
   enddo
   deallocate(mfd)
   deallocate(mtd)
   deallocate(ncd)
   call repoz(nin)
   call findf(mata,1,451,nin)
   math=mata
   mfh=1
   mth=451
   return
   end subroutine secdic

   subroutine intgio(nin,nout,nscr,a,nb,nw)
   !--------------------------------------------------------------------
   ! utility routine for endf/b coded and blocked binary tapes.
   ! read, write, and/or convert one intg record.
   ! positive units are coded, negative ones are blocked binary.
   ! if any unit is zero, it is not used. Parameter nw determines
   ! the number of entries read or written, as well as the format
   ! for formatted files; nw is an input quantity.  If 0<nw<7 then
   ! nw is interpreted as ndigit and the corresponding array length
   ! is set internally by redefining nw. Parameter nb is always zero.
   ! ndigit=6 has no blank after the two indices, (2i5,8i7) in endf-102;
   ! it was read and written with 1x (DLA, IAEA, 31 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nin,nout,nscr,nb,nw
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::j
   integer::ia(20)
   integer,dimension(6),parameter::nwdig=(/0,20,15,13,11,10/)

   !--check number of digits
   nb=0
   if (nw.gt.0.and.nw.le.6) nw=nwdig(nw)

   !--input
   if (nin.lt.0) then
      inin=iabs(nin)
      read(inin) math,mfh,mth,nb,nw,(a(j),j=1,nw)
   else if (nin.gt.0) then
      if (nw.eq.20) then
        read(nin,'(2i5,1x,18i3,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.15) then
        read(nin,'(2i5,1x,13i4,3x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.13) then
        read(nin,'(2i5,1x,11i5,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.11) then
        read(nin,'(2i5,1x,9i6,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.10) then
        read(nin,'(2i5,8i7,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else
        call error('intgio','1invalid nw',' ')
      end if
      do j=1,nw
         a(j)=ia(j)
      enddo
   endif

   !--output
   if (nout.eq.0.and.nscr.eq.0) return
   inout=iabs(nout)
   if (nout.lt.0) then
      write(inout) math,mfh,mth,nb,nw,(a(j),j=1,nw)
      inout=0
   endif
   inscr=iabs(nscr)
   if (nscr.lt.0) then
      write(inscr) math,mfh,mth,nb,nw,(a(j),j=1,nw)
      inscr=0
   endif

   !--format the output
   do j=1,nw
     ia(j)=nint(a(j))
   end do
   if (nscr.gt.0) then
      if (nw.eq.20) then
        write(nscr,'(2i5,1x,18i3,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.15) then
        write(nscr,'(2i5,1x,13i4,3x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.13) then
        write(nscr,'(2i5,1x,11i5,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.11) then
        write(nscr,'(2i5,1x,9i6,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.10) then
        write(nscr,'(2i5,8i7,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else
        call error('intgio','2invalid nw',' ')
      end if
      nsc=nsc+1
      if (nsc.gt.99999) nsc=0
   endif
   if (nout.gt.0) then
      if (nw.eq.20) then
        write(nout,'(2i5,1x,18i3,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.15) then
        write(nout,'(2i5,1x,13i4,3x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.13) then
        write(nout,'(2i5,1x,11i5,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.11) then
        write(nout,'(2i5,1x,9i6,1x,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else if (nw.eq.10) then
        write(nout,'(2i5,8i7,i4,i2,i3,i5)')&
          (ia(j),j=1,nw),math,mfh,mth,nsp
      else
        call error('intgio','3invalid nw',' ')
      end if
      nsh=nsh+1
      if (nsh.gt.99999) nsh=0
   endif
   return
   end subroutine intgio

   subroutine lineio(nin,nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for bcd ENDF tapes.
   ! Read and/or write one line of floating point data from nin
   ! to nout and nscr.  If any unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr
   ! internals
   integer::k
   character(11)::field(6)

   !--input
   if (nin.gt.0) then
      read(nin,'(6e11.0,i4,i2,i3,i5)') ah,math,mfh,mth,nsp
      nah=6
   endif

   !--output
   if (nout.ne.0) then
      do k=1,6
         field(k)='           '
         if (k.le.nah) then
            call a11(ah(k),field(k))
         endif
      enddo
      write(nout,'(6a11,i4,i2,i3,i5)') (field(k),k=1,6),math,mfh,mth,nsh
      nsh=nsh+1
      if (nsh.gt.99999) nsh=1
   endif
   if (nscr.ne.0) then
      do k=1,6
         field(k)='           '
         if (k.le.nah) then
            call a11(ah(k),field(k))
         endif
      enddo
      write(nscr,'(6a11,i4,i2,i3,i5)') (field(k),k=1,6),math,mfh,mth,nsc
      nsc=nsc+1
      if (nsc.gt.99999) nsc=1
   endif
   return
   end subroutine lineio

   subroutine a11(x,hx)
   !--------------------------------------------------------------------
   ! Convert x to ENDF 11-column format as a string in hx.  Normally,
   ! hx has the forms +1.234567+6, +1.23456-38, or -1.2345+308.
   ! If ix=1 and x is between 1.0 and 1.e7, the 9 significant-figure
   ! extended precision forms +1.23456789, +12.3456789, ...,
   ! +123456.789 in f format are allowed as sometimes needed for
   ! resonance shapes.
   !--------------------------------------------------------------------
   ! externals
   real(kr)::x
   character(11)::hx
   ! internals
   character(1)::s
   real(kr)::ff,xx,f
   integer::n
   real(kr),parameter::zero=0
   real(kr),parameter::tenth=0.1e0_kr
   real(kr),parameter::onem=.999999999e0_kr
   real(kr),parameter::one=1
   real(kr),parameter::ten=10
   real(kr),parameter::tmil=.999999999e7_kr
   real(kr),parameter::up=.000000001e0_kr
   real(kr),parameter::top7=9.9999995e0_kr
   real(kr),parameter::top6=9.999995e0_kr
   real(kr),parameter::top5=9.99995e0_kr
   real(kr),parameter::top9=9.999999995e0_kr
   real(kr),parameter::bot9=9.99999995e0_kr

   !--check for zero as a special case
   if (x.ne.zero) go to 100
      f=0
      s='+'
      n=0
      go to 160
   100 if (x.gt.tenth.and.x.lt.tmil) go to 130

   !--normal seven, six, and five sig-fig forms
   xx=x
   n=int(log10(abs(xx)))
   if (abs(xx).lt.one) go to 110
      ff=xx/ten**n
      s='+'
      if (iabs(n).lt.10.and.abs(ff).lt.top7) go to 120
      if (iabs(n).lt.100.and.iabs(n).ge.10.and.&
        abs(ff).lt.top6) go to 120
      if (iabs(n).ge.100.and.abs(ff).lt.top5) go to 120
      ff=ff/ten
      ff=ff+up
      n=n+1
      go to 120
   110 n=1-n
      ff=xx*ten**n
      s='-'
      if (iabs(n).lt.10.and.abs(ff).lt.top7) go to 120
      if (iabs(n).lt.100.and.iabs(n).ge.10.and.&
        abs(ff).lt.top6) go to 120
      if (iabs(n).ge.100.and.abs(ff).lt.top5) go to 120
      ff=ff/ten
      ff=ff+up
      n=n-1
      if (n.gt.0) go to 120
      s='+'
   120 f=ff
   160 if (iabs(n).lt.10) then
         write(hx,'(f9.6,a,i1)') f,s,n
      else if (iabs(n).lt.100) then
         write(hx,'(f8.5,a,i2)') f,s,n
      else
         write(hx,'(f7.4,a,i3)') f,s,n
      endif
      return

   !--extended nine sig-fig form
  130 n=int(log10(abs(x)))
      if (abs(x).lt.onem) go to 140
      f=x/ten**n
      s='+'
      if (iabs(n).lt.10.and.abs(f).lt.top9) go to 150
      if (iabs(n).ge.10.and.abs(f).lt.bot9) go to 150
      f=f/ten
      n=n+1
      go to 150
  140 f=x
      s='-'
      n=-1
  150 continue
   if (n.le.0) write(hx,'(f11.8)') f
   if (n.eq.1) write(hx,'(1p,f11.7)') f
   if (n.eq.2) write(hx,'(2p,f11.6)') f
   if (n.eq.3) write(hx,'(3p,f11.5)') f
   if (n.eq.4) write(hx,'(4p,f11.4)') f
   if (n.eq.5) write(hx,'(5p,f11.3)') f
   if (n.eq.6) write(hx,'(6p,f11.2)') f
   if (n.eq.-1) n=1
   if (f.gt.onem.and.hx(10:11).eq.'00') write(hx,'(f9.6,a,i1)') f,s,n
   if (f.gt.tenth.and.f.lt.onem.and.hx(11:11).eq.'0')&
     write(hx,'(1p,f9.6,a,i1)') f,s,n
   return
   end subroutine a11

   subroutine tablio(nin,nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for bcd ENDF tapes.
   ! Read and/or write the interpolation table for a TAB1 or TAB2
   ! record.  If any unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr
   ! internals
   integer::i,j,ip2,ipend,nterm

   if (nin.ne.0) nr=n1h
   do i=1,nr,3
      ip2=i+2
      ipend=ip2
      if (ip2.gt.nr) ipend=nr
      nterm=ipend-i+1
      if (nin.ne.0) then
         read(nin,'(6i11,i4,i2,i3,i5)')&
           (nbt(j),jnt(j),j=i,ip2),math,mfh,mth,nsp
      endif
      if (nout.ne.0) then
         if (nterm.eq.1) then
            write(nout,'(2i11,44x,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsh
         else if (nterm.eq.2) then
            write(nout,'(4i11,22x,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsh
         else if (nterm.eq.3) then
            write(nout,'(6i11,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsh
         endif
         nsh=nsh+1
         if (nsh.gt.99999) nsh=1
      endif
      if (nscr.ne.0) then
         if (nterm.eq.1) then
            write(nscr,'(2i11,44x,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsc
         else if (nterm.eq.2) then
            write(nscr,'(4i11,22x,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsc
         else if (nterm.eq.3) then
            write(nscr,'(6i11,i4,i2,i3,i5)')&
              (nbt(j),jnt(j),j=i,ipend),math,mfh,mth,nsc
         endif
         nsc=nsc+1
         if (nsc.gt.99999) nsc=1
      endif
   enddo
   return
   end subroutine tablio

   subroutine hollio(nin,nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for bcd ENDF tapes.
   ! Read and/or write one line of Hollerith information from
   ! nin to nout and nscr.  If any unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr

   !--input
   if (nin.ne.0) then
      read(nin,'(16a4,a2,i4,i2,i3,i5)') hol,math,mfh,mth,nsp
   endif

   !--output
   if (nout.ne.0) then
      write(nout,'(16a4,a2,i4,i2,i3,i5)') hol,math,mfh,mth,nsh
      if (nsh.gt.99999) nsh=1
      nsh=nsh+1
   endif
   if (nscr.ne.0) then
      write(nscr,'(16a4,a2,i4,i2,i3,i5)') hol,math,mfh,mth,nsc
      if (nsc.gt.99999) nsc=1
      nsc=nsc+1
   endif
   return
   end subroutine hollio

   subroutine tosend(nin,nout,nscr,a)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or blocked binary tapes.
   ! Skip or copy through the SEND card.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   use util ! provide error
   ! externals
   integer::nin,nout,nscr
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::mat,mf,mt,ns,i,nb,nw
   character(4)::t(17)

   !--mode conversion not allowed
   if (nin.gt.0.and.(nout.lt.0.or.nscr.lt.0))&
     call error('tosend','mode conversion not allowed.',' ')
   if (nin.lt.0.and.(nout.gt.0.or.nscr.gt.0))&
     call error('tosend','mode conversion not allowed.',' ')

   !--bcd/binary input/output until send is read
   mt=1
   do while (mt.gt.0)
      if (nin.gt.0) then
         read(nin,'(16a4,a2,i4,i2,i3,i5)') (t(i),i=1,17),mat,mf,mt,ns
         if (nscr.ne.0) then
            write(nscr,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsc
            nsc=nsc+1
            if (nsc.gt.99999) nsc=1
         endif
         if (nout.ne.0) then
            write(nout,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsh
            nsh=nsh+1
            if (nsh.gt.99999) nsh=1
         endif
      else
         inin=iabs(nin)
         read(inin)mat,mf,mt,nb,nw,(a(i),i=1,nw)
         if (nscr.ne.0) then
            inscr=iabs(nscr)
            write(inscr)mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
         if (nout.ne.0) then
            inout=iabs(nout)
            write(inout)mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
      endif
   enddo
   return
   end subroutine tosend

   subroutine tofend(nin,nout,nscr,a)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or blocked binary tapes.
   ! Skip or copy through the FEND card.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nin,nout,nscr
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::mat,mf,mt,ns,i,nb,nw
   character(4)::t(17)

   !--mode conversion not allowed
   if (nin.gt.0.and.(nout.lt.0.or.nscr.lt.0))&
     call error('tofend','mode conversion not allowed.',' ')
   if (nin.lt.0.and.(nout.gt.0.or.nscr.gt.0))&
     call error('tofend','mode conversion not allowed.',' ')

   !--bcd/binary input/output until fend is read
   mf=1
   do while (mf.gt.0)
      if (nin.gt.0) then
         read(nin,'(16a4,a2,i4,i2,i3,i5)') (t(i),i=1,17),mat,mf,mt,ns
         if (nscr.ne.0) then
            write(nscr,'(16a4,a2,i4,i2,i3,i5)')&
             (t(i),i=1,17),mat,mf,mt,nsc
            nsc=nsc+1
            if (nsc.gt.99999) nsc=1
         endif
         if (nout.ne.0) then
            write(nout,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsh
            nsh=nsh+1
            if (nsh.gt.99999) nsh=1
         endif
      else
         inin=iabs(nin)
         read(inin) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         if (nscr.ne.0) then
            inscr=iabs(nscr)
            write(inscr) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
         if (nout.ne.0) then
            inout=iabs(nout)
            write(inout) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
      endif
   enddo
   return
   end subroutine tofend

   subroutine tomend(nin,nout,nscr,a)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or blocked binary tapes.
   ! Skip or copy through the MEND card.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nin,nout,nscr
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::mat,mf,mt,ns,i,nb,nw
   character(4)::t(17)

   !--mode conversion not allowed
   if (nin.gt.0.and.(nout.lt.0.or.nscr.lt.0))&
     call error('tomend','mode conversion not allowed.',' ')
   if (nin.lt.0.and.(nout.gt.0.or.nscr.gt.0))&
     call error('tomend','mode conversion not allowed.',' ')

   !--bcd/binary input/output until mend is read
   mat=1
   do while (mat.gt.0)
      if (nin.gt.0) then
         read(nin,'(16a4,a2,i4,i2,i3,i5)') (t(i),i=1,17),mat,mf,mt,ns
         if (nscr.ne.0) then
            write(nscr,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsc
            nsc=nsc+1
            if (nsc.gt.99999) nsc=1
         endif
         if (nout.ne.0) then
            write(nout,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsh
            nsh=nsh+1
            if (nsh.gt.99999) nsh=1
         endif
      else
         inin=iabs(nin)
         read(inin) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         if (nscr.ne.0) then
            inscr=iabs(nscr)
            write(inscr) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
         if (nout.ne.0) then
            inout=iabs(nout)
            write(inout) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
      endif
   enddo
   return
   end subroutine tomend

   subroutine totend(nin,nout,nscr,a)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or blocked binary tapes.
   ! Skip or copy through the TEND card.
   ! Positive units are bcd, negative ones are blocked binary.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   integer::nin,nout,nscr
   real(kr)::a(*)
   ! internals
   integer::inin,inout,inscr
   integer::mat,mf,mt,ns,i,nb,nw
   character(4)::t(17)

   !--mode conversion not allowed
   if (nin.gt.0.and.(nout.lt.0.or.nscr.lt.0))&
     call error('totend','mode conversion not allowed.',' ')
   if (nin.lt.0.and.(nout.gt.0.or.nscr.gt.0))&
     call error('totend','mode conversion not allowed.',' ')

   !--bcd/binary input/output until tend is read
   mat=1
   do while (mat.gt.-1)
      if (nin.gt.0) then
         read(nin,'(16a4,a2,i4,i2,i3,i5)') (t(i),i=1,17),mat,mf,mt,ns
         if (nscr.ne.0) then
            write(nscr,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsc
            nsc=nsc+1
            if (nsc.gt.99999) nsc=1
         endif
         if (nout.ne.0) then
            write(nout,'(16a4,a2,i4,i2,i3,i5)')&
              (t(i),i=1,17),mat,mf,mt,nsh
            nsh=nsh+1
            if (nsh.gt.99999) nsh=1
         endif
      else
         inin=iabs(nin)
         read(inin) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         if (nscr.ne.0) then
            inscr=iabs(nscr)
            write(inscr) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
         if (nout.ne.0) then
            inout=iabs(nout)
            write(inout) mat,mf,mt,nb,nw,(a(i),i=1,nw)
         endif
      endif
   enddo
   return
   end subroutine totend

   subroutine asend(nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or blocked binary tapes.
   ! Write a SEND card with blanks.
   ! If a unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nout,nscr
   ! internals
   integer::inout,inscr
   integer::nb,nw
   real(kr)::z

   nb=0
   nw=6
   z=0
   mth=0
   if (nout.gt.0) then
      nsh=99999
      write(nout,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsh
      nsh=1
   endif
   if (nout.lt.0) then
      inout=iabs(nout)
      write(inout)math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   if (nscr.gt.0) then
      nsc=99999
      write(nscr,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsc
      nsc=1
   endif
   if (nscr.lt.0) then
      inscr=iabs(nscr)
      write(inscr)math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   return
   end subroutine asend

   subroutine afend(nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or block binary tapes.
   ! Write a FEND card with blanks.
   ! If a unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nout,nscr
   ! internals
   integer::inout,inscr
   integer::nb,nw
   real(kr)::z

   nb=0
   nw=6
   z=0
   mfh=0
   mth=0
   if (nout.gt.0) then
      nsh=0
      write(nout,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsh
      nsh=nsh+1
   endif
   if (nout.lt.0) then
      inout=iabs(nout)
      write(inout) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   if (nscr.gt.0) then
      nsc=0
      write(nscr,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsc
      nsc=nsc+1
   endif
   if (nscr.lt.0) then
      inscr=iabs(nscr)
      write(inscr) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   return
   end subroutine afend

   subroutine amend(nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or block binary tapes.
   ! Write a MEND card with blanks.
   ! If a unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nout,nscr
   ! internals
   integer::inout,inscr
   integer::nb,nw
   real(kr)::z

   nb=0
   nw=6
   z=0
   math=0
   mfh=0
   mth=0
   if (nout.gt.0) then
      nsh=0
      write(nout,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsh
      nsh=nsh+1
   endif
   if (nout.lt.0) then
      inout=iabs(nout)
      write(inout) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   if (nscr.gt.0) then
      nsc=0
      write(nscr,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsc
      nsc=nsc+1
   endif
   if (nscr.lt.0) then
      inscr=iabs(nscr)
      write(inscr) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   return
   end subroutine amend

   subroutine atend(nout,nscr)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF bcd or block binary tapes.
   ! Write a TEND card with blanks.
   ! If a unit is zero, it is not used.
   !--------------------------------------------------------------------
   ! externals
   integer::nout,nscr
   ! internals
   integer::inout,inscr
   integer::nb,nw
   real(kr)::z

   nb=0
   nw=6
   z=0
   math=-1
   mfh=0
   mth=0
   if (nout.gt.0) then
      nsh=0
      write(nout,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsh
      nsh=nsh+1
   endif
   if (nout.lt.0) then
      inout=iabs(nout)
      write(inout) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   if (nscr.gt.0) then
      nsc=0
      write(nscr,'(66x,i4,i2,i3,i5)') math,mfh,mth,nsc
      nsc=nsc+1
   endif
   if (nscr.lt.0) then
      inscr=iabs(nscr)
      write(inscr) math,mfh,mth,nb,nw,z,z,z,z,z,z
   endif
   return
   end subroutine atend

   subroutine skip6(nin,nout,nscr,a,law)
   !--------------------------------------------------------------------
   ! Utility routine for ENDF File 6.
   ! Skip the next subsection in the current section (MT).
   !--------------------------------------------------------------------
   ! externals
   integer::nin,nout,nscr,law
   real(kr)::a(*)
   ! internals
   integer::ne,ie,nmu,imu,nb,nw

   ! negative laws, law 0, 3 and 4 have no law dependent structure so no
   ! need to skip over it
   if (law.eq.6) then
      call contio(nin,nout,nscr,a(1),nb,nw)
   else if (law.eq.1.or.law.eq.2.or.law.eq.5) then
      call tab2io(nin,nout,nscr,a(1),nb,nw)
      ne=n2h
      do ie=1,ne
         call listio(nin,nout,nscr,a(1),nb,nw)
         do while (nb.ne.0)
            call moreio(nin,nout,nscr,a(1),nb,nw)
         enddo
      enddo
   else if (law.eq.7) then
      call tab2io(nin,nout,nscr,a(1),nb,nw)
      ne=n2h
      do ie=1,ne
         call tab2io(nin,nout,nscr,a(1),nb,nw)
         nmu=n2h
         do imu=1,nmu
            call tab1io(nin,nout,nscr,a(1),nb,nw)
            do while (nb.ne.0)
               call moreio(nin,nout,nscr,a(1),nb,nw)
            enddo
         enddo
      enddo
   endif
   return
   end subroutine skip6

   subroutine findf(mat,mf,mt,ntape)
   !--------------------------------------------------------------------
   ! Find specified section on an ENDF format tape.
   ! If ntape lt 0, it is assumed to be in binary mode.
   ! If mt=0, find the first section in MAT,MF.
   ! If mf=0, find the first file in MAT.
   ! Routine searches up or down and leaves tape positioned
   ! to read the *head* card for the section requested.
   !--------------------------------------------------------------------
   use util ! provides skiprz,error
   ! externals
   integer::mat,mf,mt,ntape
   ! internals
   integer::math,mfh,mth,matl,mfl,itape,igo
   character strng*60

   !---read first card and determine whether to read up or down.
   itape=iabs(ntape)
   100 continue
   if (ntape.gt.0) then
      read(itape,'(66x,i4,i2,i3)') math,mfh,mth
   else
      read(itape)math,mfh,mth
   endif

   !--test for mat
   if (math.eq.0) go to 100
   if (math.eq.mat) go to 120
   igo=+1
   if (math.eq.-1) igo=-1
   if (math.gt.mat) igo=-1
   go to 200

   !--test for file
   120 continue
   if (mf.eq.0) go to 300
   if (mfh.eq.mf) go to 130
   if (mfh.eq.0) go to 100
   igo=+1
   if (mfh.gt.mf) igo=-1
   go to 200

   !--test for section
   130 continue
   if (mt.eq.0) go to 300
   if (mth.eq.mt) go to 300
   if (mth.eq.0) call skiprz(ntape,-2)
   if (mth.eq.0) go to 100
   igo=+1
   if (mth.gt.mt) igo=-1
   go to 200

   !--search up or down for section
   200 continue
   if (igo.lt.0) call skiprz(ntape,-2)
   if (igo.lt.0) matl=math
   if (igo.lt.0) mfl=mfh
   if (ntape.gt.0) then
      read(itape,'(66x,i4,i2,i3)') math,mfh,mth
   else
      read(itape)math,mfh,mth
   endif

   !--test for mat
   if (math.eq.mat) go to 230
   if (igo.lt.0) go to 220
   if (math.gt.mat.or.math.eq.-1) go to 400
   go to 200
   220 continue
   if (math.lt.mat.and.math.ne.0) go to 400
   if (math.eq.matl.and.mfl.eq.0.and.mfh.eq.0) igo=+1
   go to 200

   !--test for file
   230 continue
   if (mf.eq.0) go to 300
   if (mfh.eq.mf) go to 240
   if (mfh.eq.0) go to 200
   if (igo.lt.0.and.mfh.lt.mf) go to 400
   if (igo.gt.0.and.mfh.gt.mf) go to 400
   go to 200

   !--test for section
   240 continue
   if (mt.eq.0) go to 300
   if (mth.eq.mt) go to 300
   if (mth.eq.0) go to 200
   go to 200

   !--desired section has been found
   !--backspace to card before head card
   300 continue
   call skiprz(ntape,-2)
   if (ntape.gt.0) then
      read(itape,'(66x,i4,i2,i3)') math,mfh,mth
   else
      read(itape)math,mfh,mth
   endif
   if (mth.gt.0) go to 300
   if (mt.eq.0.and.mfh.gt.0) go to 300
   if (mf.eq.0.and.math.eq.mat) go to 300
   return

   !--desired section is not on itape.  write message.
   400 continue
   write(strng,'('' mat'',i4,'' mf'',i2,'' mt'',i3,&
     &'' not on tape '',i3)') mat,mf,mt,itape
   call error('findf',strng,' ')
   return
   end subroutine findf

   subroutine terp1(x1,y1,x2,y2,x,y,i)
   !--------------------------------------------------------------------
   ! Interpolate one point, where
   ! (x1,y1) and (x2,y2) are the end points of the line,
   ! (x,y) is the interpolated point,
   ! i is the interpolation code, and
   ! thr6 is the kinematic threshold for i=6 (thr6.ge.0.).
   !--------------------------------------------------------------------
   ! externals
   real(kr)::x1,y1,x2,y2,x,y
   integer::i
   ! internals
   real(kr)::a,b,t
   real(kr),parameter::zero=0

   !--make sure x2 .ne. x1
   if (x2.eq.x1) then
      y=y1
      return
   endif

   !--y is constant
   if (i.eq.1.or.y2.eq.y1.or.x.eq.x1) then
      y=y1

   !--y is linear in x.  also for the ln(y) laws 4 and 5 when an end
   !--point is zero or y changes sign: ln(y) is not defined there
   !--(it gave zero, or nan for i=4 with y1=0)
   !--(DLA, IAEA, 21 Dec 2026)
   else if (i.eq.2.or.((i.eq.4.or.i.eq.5).and.&
     min(y1,y2).le.zero.and.max(y1,y2).ge.zero)) then
      y=y1+(x-x1)*(y2-y1)/(x2-x1)

   !--y is linear in ln(x)
   else if (i.eq.3) then
      y=y1+log(x/x1)*(y2-y1)/log(x2/x1)

   !--ln(y) is linear in x
   else if (i.eq.4) then
      y=y1*exp((x-x1)*log(y2/y1)/(x2-x1))

   !--ln(y) is linear in ln(x)
   else if (i.eq.5) then
      y=y1*exp(log(x/x1)*log(y2/y1)/log(x2/x1))

   !--coulomb penetrability law (charged particles only)
   else if (i.eq.6) then
      if (y1.eq.zero) then
         y=y1
      else
         t=sqrt(x1-thr6)
         b=log((x2*y2)/(x1*y1))
         b=b/(1/t-1/sqrt(x2-thr6))
         a=exp(b/t)*x1*y1
         y=(a/x)*exp(-b/sqrt(x-thr6))
      endif
   endif
   return
   end subroutine terp1

   subroutine intega(f,x1,x2,a,ip,ir)
   !--------------------------------------------------------------------
   ! Integrate from x1 to x2 in the TAB1 record packed in a.
   ! Assume function is zero outside the range of the table.
   ! The contribution of each panel in the data is computed
   ! analytically in function gral.  On entry, ip and ir are
   ! starting estimates for the first data point greater than
   ! x1 and the corresponding interpolation range.  Initialize
   ! them to 2 and 1 before first call.
   !--------------------------------------------------------------------
   ! externals
   real(kr)::f,x1,x2
   real(kr)::a(*)
   integer::ip,ir
   ! internals
   integer::nr,np,jr,jp,int,it
   real(kr)::xlo,xhi

   !--initialize integral.  set up limits and pointers
   f=0
   nr=nint(a(5))
   np=nint(a(6))
   if (ip.gt.np) ip=np
   if (ir.gt.nr) ir=nr
   jr=5+2*ir
   jp=5+2*nr+2*ip

   !--locate first data point greater than x1
   110 continue
   if (x1.lt.a(jp)) go to 120
   if (ip.eq.np) go to 170
   ! move up
   jp=jp+2
   ip=ip+1
   it=nint(a(jr))
   if (ip.le.it) go to 110
   jr=jr+2
   ir=ir+1
   go to 110
   120 continue
   if (x1.ge.a(jp-2)) go to 130
   if (ip.gt.2) go to 125
   if (x2.le.a(jp-2)) go to 170
   xlo=a(jp-2)
   go to 150
   125 continue
   ! move down
   jp=jp-2
   ip=ip-1
   if (ir.eq.1) go to 110
   it=nint(a(jr-2))
   if (ip.gt.it) go to 110
   jr=jr-2
   ir=ir-1
   go to 110

   !--accumulate contributions to integral
   130 continue
   xlo=x1
   150 continue
   xhi=a(jp)
   if (xhi.gt.x2) xhi=x2
   int=nint(a(jr+1))
   f=f+gral(a(jp-2),a(jp-1),a(jp),a(jp+1),xlo,xhi,int)
   if (xhi.eq.x2) go to 170
   if (ip.eq.np) go to 170
   xlo=xhi
   jp=jp+2
   ip=ip+1
   it=nint(a(jr))
   if (ip.le.it) go to 150
   jr=jr+2
   ir=ir+1
   go to 150

   !--integral is complete
   170 continue
   return
   end subroutine intega

   subroutine terpa(y,x,xnext,idis,a,ip,ir)
   !--------------------------------------------------------------------
   ! Interpolate for y(x) in the TAB1 record packed in a.  Return zero
   ! if x is outside the range of the table.   Here xnext is the next
   ! data grid point greater than x.  On entry, ip and ir are starting
   ! estimates for the first data point greater than x and the
   ! corresponding interpolation range.  Initialize them to 2 and 1
   ! before first call to routine.
   !--------------------------------------------------------------------
   ! externals
   real(kr)::y,x,xnext
   real(kr)::a(*)
   integer::idis,ip,ir
   integer::nr,np,jr,jp,int,it
   real(kr),parameter::shade=1.00001e0_kr
   real(kr),parameter::xbig=1.e12_kr
   real(kr),parameter::zero=0

   !--set up limits and pointers
   nr=nint(a(5))
   np=nint(a(6))
   if (ir.gt.nr) ir=nr
   if (ip.gt.np) ip=np
   jr=5+2*ir
   jp=5+2*nr+2*ip
   idis=0

   !--locate interpolation interval and law for x
   110 continue
   if (x.lt.a(jp)) go to 120
   if (ip.eq.np) go to 150
   ! move up
   jp=jp+2
   ip=ip+1
   it=nint(a(jr))
   if (ip.le.it) go to 110
   jr=jr+2
   ir=ir+1
   go to 110
   120 continue
   if (x.gt.a(jp-2)) go to 130
   if (x.eq.a(jp-2)) go to 140
   if (ip.eq.2) go to 170
   ! move down
   jp=jp-2
   ip=ip-1
   if (ir.eq.1) go to 110
   it=nint(a(jr-2))
   if (ip.gt.it) go to 110
   jr=jr-2
   ir=ir-1
   go to 110

   !--interpolate for y in this interval
   130 continue
   int=nint(a(jr+1))
   call terp1(a(jp-2),a(jp-1),a(jp),a(jp+1),x,y,int)
   xnext=a(jp)
   if (int.eq.1) idis=1
   if (ip.eq.np) return
   if (a(jp+2).eq.xnext) idis=1
   return
   140 continue
   y=a(jp-1)
   int=nint(a(jr+1))
   xnext=a(jp)
   if (int.eq.1) idis=1
   if (ip.eq.np) return
   if (a(jp+2).eq.xnext) idis=1
   return

   !--special branch for last point and above
   150 continue
   if (x.lt.shade*a(jp)) go to 160
   y=0
   xnext=xbig
   return
   160 continue
   y=a(jp+1)
   xnext=xbig
   if (y.gt.zero) xnext=shade*shade*a(jp)
   return

   !--special branch for x below first point
   170 continue
   y=0
   xnext=a(jp-2)
   idis=1
   return
   end subroutine terpa

   real(kr) function gral(xl,yl,xh,yh,x1,x2,int)
   !--------------------------------------------------------------------
   ! Compute the integral from x1 to x2 of the function described
   ! by the endpoints (xl,yl) and (xh,yh) and the ENDF interpolation \
   ! scheme int.
   !--------------------------------------------------------------------
   use util ! provides error
   ! externals
   real(kr)::xl,yl,xh,yh,x1,x2
   integer::int
   ! internals
   integer::law
   real(kr)::a,b,z
   ! limit between the series and the closed expressions of laws 3-5.
   ! the series of laws 4 and 5 end at z**2/6: with 0.1 (lanl) errors
   ! up to 4e-5; with 1e-3 both are better than 1e-9
   ! (DLA, IAEA, 21 Dec 2026)
   real(kr),parameter::break=1.e-3_kr
   real(kr),parameter::zero=0
   real(kr),parameter::one=1

   !--trivial case.
   gral=0
   if (x2.eq.x1) return

   !--process according to interpolation scheme.
   if (x2.lt.x1) call error('gral','x2 lt x1.',' ')

   !--ln(y) laws with a zero end point or a change of sign: linear
   !--in x in that interval, as in terp1 (nan with a zero before)
   !--(DLA, IAEA, 21 Dec 2026)
   law=int
   if ((int.eq.4.or.int.eq.5).and.&
     min(yl,yh).le.zero.and.max(yl,yh).ge.zero) law=2

   !--y is constant
   if (law.eq.1) then
      gral=(x2-x1)*yl

   !--y is linear in x.
   else if (law.eq.2) then
      b=(yh-yl)/(xh-xl)
      a=yl-b*xl
      gral=(x2-x1)*(a+b*(x2+x1)/2)

   !--y is linear in ln(x)
   else if (law.eq.3) then
      if ((xl.le.zero).or.(xh.le.zero)) then
         ! default to linear-linear
         b=(yh-yl)/(xh-xl)
         a=yl-b*xl
         gral=(x2-x1)*(a+b*(x2+x1)/2)
      else
         b=(yh-yl)/log(xh/xl)
         z=(x2-x1)/x1
         if (abs(z).le.break) then
            gral=(x2-x1)*(yl+b*log(x1/xl))+b*x1*z*z*(1+&
              z*(-one/3+z*(one/6-z/10)))/2
         else
            gral=(x2-x1)*(yl+b*log(x1/xl))+b*x1*(1+&
              (x2/x1)*(log(x2/x1)-1))
         endif
      endif

   !--ln(y) linear in x.
   else if (law.eq.4) then
      if ((yl.lt.zero).or.(yh.lt.zero)) then
         ! default to linear-linear
         b=(yh-yl)/(xh-xl)
         a=yl-b*xl
         gral=(x2-x1)*(a+b*(x2+x1)/2)
      else
         b=log(yh/yl)/(xh-xl)
         a=log(yl)-b*xl
         z=(x2-x1)*b
         if (abs(z).le.break) then
            gral=exp(a+b*x1)*(x2-x1)*(1+z*(one/2+z/6))
         else
            gral=exp(a+b*x1)*(exp(z)-1)/b
         endif
      endif

   !--ln(y) is linear in ln(x).
   else if (law.eq.5) then
      if ((xl.le.zero).or.(xh.le.zero)) then
         ! default to ln(y) linear in x
         if ((yl.lt.zero).or.(yh.lt.zero)) then
            ! default to linear-linear
            b=(yh-yl)/(xh-xl)
            a=yl-b*xl
            gral=(x2-x1)*(a+b*(x2+x1)/2)
         else
            b=log(yh/yl)/(xh-xl)
            a=log(yl)-b*xl
            z=(x2-x1)*b
            if (abs(z).le.break) then
               gral=exp(a+b*x1)*(x2-x1)*(1+z*(one/2+z/6))
            else
               gral=exp(a+b*x1)*(exp(z)-1)/b
            endif
         endif
      else if ((yl.lt.zero).or.(yh.lt.zero)) then
         ! default to y is linear in ln(x)
         if ((xl.le.zero).or.(xh.le.zero)) then
            ! default to linear-linear
            b=(yh-yl)/(xh-xl)
            a=yl-b*xl
            gral=(x2-x1)*(a+b*(x2+x1)/2)
         else
            b=(yh-yl)/log(xh/xl)
            z=(x2-x1)/x1
            if (abs(z).le.break) then
               gral=(x2-x1)*(yl+b*log(x1/xl))+b*x1*z*z*(1+&
                 z*(-one/3+z*(one/6-z/10)))/2
            else
               gral=(x2-x1)*(yl+b*log(x1/xl))+b*x1*(1+&
                 (x2/x1)*(log(x2/x1)-1))
            endif
         endif
      else
         b=log(yh/yl)/log(xh/xl)
         z=(b+1)*log(x2/x1)
         if (abs(z).le.break) then
            gral=yl*x1*((x1/xl)**b)*log(x2/x1)*(1+z*(one/2+z/6))
         else
            gral=yl*x1*((x1/xl)**b)*(((x2/x1)**(b+1))-1)/(b+1)
         endif
      endif
   endif
   return
   end function gral

   real(kr) function tabmu(c,n,int)
   !--------------------------------------------------------------------
   ! Integral over the cosine of a tabulated distribution given as n
   ! pairs c = (mu1,f1, mu2,f2, ...) with the ENDF interpolation law
   ! int (analytic, gral).  Used to normalize the LANG=11-15 tables of
   ! File 6 (DLA, IAEA, 20 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::n,int
   real(kr)::c(*)
   ! internals
   integer::i

   tabmu=0
   do i=1,n-1
      if (c(2*i+1).gt.c(2*i-1)) tabmu=tabmu+gral(c(2*i-1),c(2*i),&
        c(2*i+1),c(2*i+2),c(2*i-1),c(2*i+1),int)
   enddo
   return
   end function tabmu

   subroutine gety1(x,xnext,idis,y1,itape,a)
   !--------------------------------------------------------------------
   ! Retrieve y1(x) from an ENDF TAB1 structure using paged bcd or
   ! blocked binary formats.  Call with x=0 to read in first page
   ! or block of data and initialize pointers.  Routine assumes values
   ! will be called in ascending order.  On return, xnext is the
   ! first data grid point greater than x unless x is the last point.
   !--------------------------------------------------------------------
   ! externals
   real(kr)::x,xnext,y1
   real(kr)::a(*)
   integer::idis,itape
   ! internals
   integer::nw,loc,ln,int
   integer::nwtot,nr,np,lt,ip1,ip2,ip,ir,nb,nbt
   real(kr)::xlast,ylast,xn
   save nwtot,nr,np,lt,ip1,ip2,ip,ir,nb,nbt,xlast,ylast
   real(kr),parameter::down=.999999e0_kr
   real(kr),parameter::xbig=1.e12_kr
   real(kr),parameter::zero=0

   !--read first page or block of data and initialize
   idis=0
   if (x.gt.zero) go to 110
   call tab1io(itape,0,0,a,nb,nw)
   nwtot=nw
   nr=nint(a(5))
   np=nint(a(6))
   lt=6+2*nr
   ip1=1
   ip2=(nw-lt)/2
   if (nb.eq.0) ip2=ip2+2
   ir=1
   ip=1
   ! check for zero extension as in mf13.
   100 continue
   loc=lt+2*(ip-ip1)+1
   xlast=a(loc)
   ylast=a(loc+1)
   xnext=xlast
   y1=ylast
   if (ylast.ne.zero) xlast=down*xlast
   if (ylast.ne.zero) return
   if (ip.ge.np-1) return
   if (a(loc+3).ne.zero.and.ip.gt.1) xnext=down*xnext
   if (a(loc+3).ne.zero) return
   ip=ip+1
   nbt=nint(a(5+2*ir))
   if (ip.gt.nbt) ir=ir+1
   if ((ip+2).le.ip2) go to 100
   a(lt+1)=a(nwtot-3)
   a(lt+2)=a(nwtot-2)
   a(lt+3)=a(nwtot-1)
   a(lt+4)=a(nwtot)
   call moreio(itape,0,0,a(lt+5),nb,nw)
   nwtot=nw+lt+4
   ip1=ip
   ip2=ip1+nw/2+1
   if (nb.eq.0) ip2=ip2+2
   go to 100

   !--is x in this panel
   110 continue
   if (x.lt.xlast) go to 200
   ln=2*(ip-ip1)+lt
   if (x.lt.a(ln+1)) go to 120
   if (ip.eq.np) go to 300

   !--no.  move up to next range.
   !--read in new page of data if needed.
   xlast=a(ln+1)
   ylast=a(ln+2)
   ip=ip+1
   nbt=nint(a(5+2*ir))
   if (ip.gt.nbt) ir=ir+1
   if ((ip+2).le.ip2) go to 110
   if (nb.eq.0) go to 120
   a(lt+1)=a(nwtot-3)
   a(lt+2)=a(nwtot-2)
   a(lt+3)=a(nwtot-1)
   a(lt+4)=a(nwtot)
   call moreio(itape,0,0,a(lt+5),nb,nw)
   nwtot=nw+lt+4
   ip1=ip
   ip2=ip1+nw/2+1
   if (nb.eq.0) ip2=ip2+2
   go to 110

   !--yes.  interpolate for desired value
   120 continue
   int=nint(a(2*ir+6))
   if (int.eq.1) idis=1
   call terp1(xlast,ylast,a(ln+1),a(ln+2),x,y1,int)
   xnext=a(ln+1)
   if ((ln+3).gt.nwtot.and.nb.eq.0) return
   xn=a(ln+3)
   if (xn.eq.xnext) idis=1
   return

   !--special branch for x outside range of table
   200 continue
   y1=0
   xnext=xlast
   return

   !--special branch for last point
   300 continue
   y1=a(ln+2)
   xlast=xbig
   xnext=xbig
   return
   end subroutine gety1

   subroutine gety2(x,xnext,idis,y2,itape,a)
   !--------------------------------------------------------------------
   ! Retrieve y2(x) from an ENDF TAB1 structure using paged bcd or
   ! blocked binary formats.  Call with x=0 to read in first page
   ! or block of data and initialize pointers.  Routine assumes
   ! values will be called in ascending order.  On return, xnext is
   ! the first data grid point greater than x unless x is the last
   ! point.  This subroutine is similar to gety1, for use when
   ! two y quantities must be retrieved simultaneously.
   !--------------------------------------------------------------------
   ! externals
   real(kr)::x,xnext,y2
   real(kr)::a(*)
   integer::idis,itape
   ! internals
   integer::nw,ln,int
   integer::nwtot,nr,np,lt,ip1,ip2,ip,ir,nb,nbt
   real(kr)::xlast,ylast,xn
   save nwtot,nr,np,lt,ip1,ip2,ip,ir,nb,nbt,xlast,ylast
   real(kr),parameter::down=.999999e0_kr
   real(kr),parameter::zero=0
   real(kr),parameter::xbig=1.e12_kr

   !--read first page or block of data and initialize
   idis=0
   if (x.gt.zero) go to 110
   call tab1io(itape,0,0,a,nb,nw)
   nwtot=nw
   nr=nint(a(5))
   np=nint(a(6))
   lt=6+2*nr
   ip1=1
   ip2=(nw-lt)/2
   if (nb.eq.0) ip2=ip2+2
   ir=1
   ip=1
   xlast=a(lt+1)
   ylast=a(lt+2)
   xnext=xlast
   y2=ylast
   if (ylast.ne.zero) xlast=down*xlast
   return

   !--is x in this panel
   110 continue
   if (x.lt.xlast) go to 200
   ln=2*(ip-ip1)+lt
   if (x.lt.a(ln+1)) go to 120
   if (ip.eq.np) go to 300

   !--no.  move up to next range.
   !--read in new page of data if needed.
   xlast=a(ln+1)
   ylast=a(ln+2)
   ip=ip+1
   nbt=nint(a(5+2*ir))
   if (ip.gt.nbt) ir=ir+1
   if ((ip+2).le.ip2) go to 110
   if (nb.eq.0) go to 120
   a(lt+1)=a(nwtot-3)
   a(lt+2)=a(nwtot-2)
   a(lt+3)=a(nwtot-1)
   a(lt+4)=a(nwtot)
   call moreio(itape,0,0,a(lt+5),nb,nw)
   nwtot=nw+lt+4
   ip1=ip
   ip2=ip1+nw/2+1
   if (nb.eq.0) ip2=ip2+2
   go to 110

   !--yes.  interpolate for desired value
   120 continue
   int=nint(a(2*ir+6))
   if (int.eq.1) idis=1
   call terp1(xlast,ylast,a(ln+1),a(ln+2),x,y2,int)
   xnext=a(ln+1)
   if ((ln+3).gt.nwtot.and.nb.eq.0) return
   xn=a(ln+3)
   if (xn.eq.xnext) idis=1
   return

   !--special branch for x outside range of table
   200 continue
   y2=0
   xnext=xlast
   return

   !--special branch for last point
   300 continue
   y2=a(ln+2)
   xlast=xbig
   xnext=xbig
   return
   end subroutine gety2

   subroutine regr3(nin,nout,mode,eg,ng,npo,ncs)
   !--------------------------------------------------------------------
   ! Copy the TAB1 record of an MF3 section, and its send record, from
   ! nin to nout on the common energy grid eg(1:ng) (increasing).
   !    mode=1  the points of the section are kept and the energies of
   !            eg inside its range that it does not have are added
   !    mode=2  the section is written at the energies of eg inside its
   !            range (a section that is zero everywhere is copied)
   ! The values at the energies that are not points of the section are
   ! interpolated lin-lin, so the function is the same; a section with
   ! another interpolation law is copied as it is.  An energy of eg is
   ! a point of the section when they agree within 1e-10 (the grids of
   ! reconr have points one unit of the ninth digit apart).
   ! The head record has been read, and written, by the caller.
   ! nout=0: the section is only read.  npo returns the number of
   ! points of the section as written and ncs its number of card images
   ! (send record not counted).  Positive units are bcd, negative
   ! ones blocked binary; the modes of nin and nout may differ.
   ! (DLA, IAEA, 23 Dec 2026)
   ! mode<0: as -mode for one TAB1 record of a section that has
   ! several (Files 10 and 13): the send record is neither read nor
   ! written; ncs counts the record as if it were alone in its
   ! section (head included).  (DLA, IAEA, 23 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides error,sigfig
   ! externals
   integer::nin,nout,mode,ng,npo,ncs
   real(kr)::eg(*)
   ! internals
   integer::nb,nw,l,nr,np,i,j,no,ibase,k,istart,iend,ib,na
   integer::mat0,mf0,mt0,imode
   real(kr)::x,y,xnx,ynx,x1,xn,e,h(4)
   logical::lcopy
   real(kr),dimension(:),allocatable::a,t,xo,yo
   real(kr),parameter::eps=1.e-10_kr
   real(kr),parameter::zero=0

   !--read the whole record
   imode=iabs(mode)
   mat0=math
   mf0=mfh
   mt0=mth
   na=npage+60
   allocate(a(na))
   l=1
   call tab1io(nin,0,0,a(l),nb,nw)
   nr=nint(a(5))
   np=nint(a(6))
   h(1:4)=a(1:4)
   if (nb.ne.0) then
      na=6+2*nr+2*np+npage+60
      allocate(t(na))
      t(1:nw)=a(1:nw)
      call move_alloc(t,a)
   endif
   l=l+nw
   do while (nb.ne.0)
      if (l+npage.gt.na) call error('regr3','storage exceeded',' ')
      call moreio(nin,0,0,a(l),nb,nw)
      l=l+nw
   enddo
   ibase=6+2*nr
   x1=a(ibase+1)
   xn=a(ibase+2*np-1)

   !--points of the section on the common grid
   lcopy=nr.ne.1.or.nint(a(8)).ne.2.or.np.lt.2.or.ng.le.0
   if (imode.eq.2.and..not.lcopy) then
      lcopy=.true.
      do i=1,np
         if (a(ibase+2*i).ne.zero) lcopy=.false.
      enddo
   endif
   allocate(xo(np+max(ng,0)+2))
   allocate(yo(np+max(ng,0)+2))
   no=0
   if (lcopy) then
      do i=1,np
         no=no+1
         xo(no)=a(ibase+2*i-1)
         yo(no)=a(ibase+2*i)
      enddo
   else if (imode.eq.1) then
      j=1
      do i=1,np
         x=a(ibase+2*i-1)
         y=a(ibase+2*i)
         no=no+1
         xo(no)=x
         yo(no)=y
         if (i.lt.np) then
            xnx=a(ibase+2*i+1)
            ynx=a(ibase+2*i+2)
            do while (j.le.ng)
               if (eg(j).ge.xnx*(1-eps)) exit
               if (eg(j).gt.x*(1+eps)) then
                  no=no+1
                  xo(no)=eg(j)
                  yo(no)=sigfig(y+(ynx-y)*(eg(j)-x)/(xnx-x),7,0)
               endif
               j=j+1
            enddo
         endif
      enddo
   else
      i=1
      do j=1,ng
         e=eg(j)
         if (e.lt.x1*(1-eps)) cycle
         if (e.gt.xn*(1+eps)) exit
         do while (i.lt.np-1)
            if (a(ibase+2*i+1).gt.e*(1+eps)) exit
            i=i+1
         enddo
         x=a(ibase+2*i-1)
         y=a(ibase+2*i)
         xnx=a(ibase+2*i+1)
         ynx=a(ibase+2*i+2)
         no=no+1
         xo(no)=e
         if (abs(e-x).le.eps*e) then
            yo(no)=y
         else if (abs(e-xnx).le.eps*e.or.xnx.le.x) then
            yo(no)=ynx
         else
            yo(no)=sigfig(y+(ynx-y)*(e-x)/(xnx-x),7,0)
         endif
      enddo
      if (no.lt.2) then
         ! no two energies of the grid in its range: as it is
         no=0
         do i=1,np
            no=no+1
            xo(no)=a(ibase+2*i-1)
            yo(no)=a(ibase+2*i)
         enddo
         lcopy=.true.
      endif
   endif
   npo=no
   ncs=2+(2*nr+5)/6+(2*no+5)/6

   !--write the record in pages
   if (nout.ne.0) then
      math=mat0
      mfh=mf0
      mth=mt0
      if (allocated(t)) deallocate(t)
      allocate(t(ibase+npage+60))
      t(1:4)=h(1:4)
      t(5)=nr
      t(6)=no
      if (lcopy) then
         t(7:ibase)=a(7:ibase)
      else
         t(7)=no
         t(8)=2
      endif
      k=ibase
      istart=1
      do
         iend=no
         if (iend-istart.ge.npage/2) iend=istart+npage/2-1
         j=k
         do ib=istart,iend
            t(j+1)=xo(ib)
            t(j+2)=yo(ib)
            j=j+2
         enddo
         nw=j
         if (k.ne.0) then
            k=0
            call tab1io(0,nout,0,t(1),nb,nw)
         else
            call moreio(0,nout,0,t(1),nb,nw)
         endif
         if (nb.eq.0) exit
         istart=iend+1
      enddo
   endif

   !--send record
   if (mode.gt.0) then
      call contio(nin,0,0,a(1),nb,nw)
      if (mfh.ne.0.and.mth.ne.0) call error('regr3',&
        'send record expected',' ')
      if (nout.ne.0) then
         math=mat0
         mfh=mf0
         mth=mt0
         call asend(nout,0)
      endif
   endif
   deallocate(a)
   deallocate(xo)
   deallocate(yo)
   if (allocated(t)) deallocate(t)
   return
   end subroutine regr3

   subroutine mrkchn(ne,en,wd,sl,e0,thr,i1,i2,es,lch)
   !--------------------------------------------------------------------
   ! Threshold placeholders of a table of spectra, one rule for heatr,
   ! groupr and acer.  Many evaluations give a table without content
   ! (0 to 1e-5 eV, 0 to 1 eV ...) not only at the threshold, where the
   ! cross section is zero, but also at the next incident energies,
   ! where it is not: the particles had no energy up to the last of
   ! them.  Only the threshold is a real point, with the products at
   ! rest in the centre of mass: the spectra are interpolated from it
   ! to the first table with content (unit base: the range of
   ! secondary energies grows with the energy available).
   !  en(ne)  incident energies of the tables
   !  wd(ne)  range of secondary energies of the continuum of each
   !          table, <0 without continuum
   !  sl(ne)  intensity of the discrete lines of each table: a table
   !          with lines (> thr) is not a placeholder
   !  e0      threshold -Q (A+1)/A; <=0 when there is none (Q>=0) or it
   !          is not known (mt5): nothing is done
   !  thr     a placeholder has a range < thr times that of the first
   !          table with content
   !  es      energy of the threshold: e0, not below the first
   !          placeholder of the evaluation
   !  i1,i2   placeholders from the threshold (i1) to the last one
   !          before the table with content (i2+1); i2=0, none
   !  lch     true when the energy of some of them is not es
   ! (DLA, IAEA, 21 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::ne,i1,i2
   real(kr)::en(ne),wd(ne),sl(ne),e0,thr,es
   logical::lch
   ! internals
   integer::i,j,ib
   real(kr),parameter::tol=1.e-5_kr
   real(kr),parameter::zero=0

   i1=0
   i2=0
   es=0
   lch=.false.
   if (e0.le.zero) return
   j=0
   do i=2,ne
      if (wd(i).gt.zero.and.wd(i-1).ge.zero.and.&
        wd(i-1).lt.thr*wd(i).and.sl(i-1).le.thr) then
         j=i
         exit
      endif
   enddo
   if (j.eq.0) return
   ib=j-1
   do while (ib.gt.1)
      if (wd(ib-1).lt.zero.or.wd(ib-1).ge.thr*wd(j).or.&
        sl(ib-1).gt.thr) exit
      ib=ib-1
   enddo
   es=max(e0,en(ib))
   if (es.ge.en(j)*(1-tol)) return
   i1=ib
   do i=ib,j-1
      if (en(i).le.es*(1+tol)) i1=i
   enddo
   i2=j-1
   lch=i2.gt.i1.or.en(i1).lt.es*(1-tol)
   return
   end subroutine mrkchn

   subroutine sumbkg(matd,ntape,n,e,bkg,a)
   !--------------------------------------------------------------------
   ! File 3 of an evaluation (neutrons) at the n energies e, in
   ! increasing order, of its unresolved range:
   !   bkg(1,i)  sum of the other reactions (competitive: inelastic
   !             levels, (n,p), (n,alpha) ...)
   !   bkg(2,i)  elastic,  bkg(3,i)  fission,  bkg(4,i)  capture
   !   bkg(5,i)  mt1 as given (only for comparison)
   ! Each reaction is interpolated with its own law.  The reactions are
   ! those that reconr adds in the total of the pendf tape: a sum is
   ! left out when its parts are given (mt4 with mt51-91, mt103-107
   ! with their levels, mt18 with mt19).
   ! For the total of the unresolved range in reconr, purr and unresr:
   ! mt1 of the evaluation may not be the sum of its reactions
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::matd,ntape,n
   real(kr)::e(n),bkg(5,n),a(*)
   ! internals
   integer::nb,nw,idis,i,k,ix
   integer::mlo(5),mhi(5)
   real(kr)::ee,enext,y
   logical::l4,l18,lp(5)
   integer,dimension(5),parameter::mlo6=(/600,650,700,750,800/)
   integer,dimension(5),parameter::mhi6=(/649,699,749,799,849/)
   integer,dimension(5),parameter::mlo5=(/700,720,740,760,780/)
   integer,dimension(5),parameter::mhi5=(/718,738,758,768,798/)

   mlo=mlo5
   mhi=mhi5
   if (iverf.ge.6) then
      mlo=mlo6
      mhi=mhi6
   endif
   bkg(1:5,1:n)=0

   !--sums whose parts are given.  (findf with mt=0 stays where the tape
   !--is when it is already in file 3: file 1 first)
   l4=.false.
   l18=.false.
   lp(1:5)=.false.
   call findf(matd,1,451,ntape)
   call findf(matd,3,0,ntape)
   mfh=3
   do while (mfh.ne.0)
      call contio(ntape,0,0,a,nb,nw)
      if (mfh.eq.0) exit
      if (mth.eq.19) l18=.true.
      if (mth.ge.51.and.mth.le.91) l4=.true.
      do k=1,5
         if (mth.ge.mlo(k).and.mth.le.mhi(k)) lp(k)=.true.
      enddo
      call tosend(ntape,0,0,a)
   enddo

   !--sums of the reactions
   call findf(matd,1,451,ntape)
   call findf(matd,3,0,ntape)
   mfh=3
   do while (mfh.ne.0)
      call contio(ntape,0,0,a,nb,nw)
      if (mfh.eq.0) exit
      ix=1
      if (mth.eq.1) ix=5
      if (mth.eq.2) ix=2
      if (mth.ge.18.and.mth.le.21) ix=3
      if (mth.eq.38) ix=3
      if (mth.eq.102) ix=4
      if (mth.eq.18.and.l18) ix=0
      if (mth.eq.4.and.l4) ix=0
      do k=1,5
         if (mth.eq.102+k.and.lp(k)) ix=0
      enddo
      if (mth.eq.3.or.mth.eq.10.or.mth.eq.101.or.mth.eq.120.or.&
        mth.eq.151.or.(mth.ge.46.and.mth.le.49).or.&
        (mth.gt.200.and.mth.lt.mlo(1))) ix=0
      if (iverf.ge.6) then
         if ((mth.gt.850.and.mth.le.870).or.mth.gt.891) ix=0
      else
         if (mth.ge.800) ix=0
      endif
      if (ix.gt.0) then
         ee=0
         call gety1(ee,enext,idis,y,ntape,a)
         do i=1,n
            ee=e(i)
            call gety1(ee,enext,idis,y,ntape,a)
            bkg(ix,i)=bkg(ix,i)+y
         enddo
      endif
      call tosend(ntape,0,0,a)
   enddo
   return
   end subroutine sumbkg

   subroutine pndtot(matd,nskip,ntape,n,e,t,a)
   !--------------------------------------------------------------------
   ! Total cross section (mf3/mt1) of a pendf tape at the n energies e
   ! (increasing), first temperature after nskip materials.  Zero
   ! without that section.  Only to check the total of the unresolved
   ! tables with lssf=0.  The tape is left rewound
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides repoz
   ! externals
   integer::matd,nskip,ntape,n
   real(kr)::e(n),t(n),a(*)
   ! internals
   integer::nb,nw,idis,i
   real(kr)::ee,enext,y

   t(1:n)=0
   call repoz(ntape)
   call tpidio(ntape,0,0,a,nb,nw)
   call findf(matd,1,451,ntape)
   call skipmt(nskip,ntape,a)
   call findf(matd,3,0,ntape)
   call contio(ntape,0,0,a,nb,nw)
   if (mfh.eq.3.and.mth.eq.1) then
      ee=0
      call gety1(ee,enext,idis,y,ntape,a)
      do i=1,n
         ee=e(i)
         call gety1(ee,enext,idis,y,ntape,a)
         t(i)=y
      enddo
   endif
   call repoz(ntape)
   return
   end subroutine pndtot

   real(kr) function thrinl(matd,ntape,a)
   !--------------------------------------------------------------------
   ! Threshold of the inelastic scattering of material matd in file 3
   ! of an endf tape: last energy with a zero value of the first level
   ! (mt51; mt4 can start before with a negligible value).  Without
   ! mt51, of mt4 or the lowest of the other levels.  Zero without any.
   ! For the competitive widths of the unresolved range (terpgx)
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::matd,ntape
   real(kr)::a(*)
   ! internals
   integer::nb,nw,idis
   real(kr)::e,enext,y,e4
   real(kr),parameter::zero=0

   thrinl=0
   egxlow=0
   e4=0
   call findf(matd,3,0,ntape)
   mfh=3
   do while (mfh.ne.0)
      call contio(ntape,0,0,a,nb,nw)
      if (mfh.eq.0.or.mth.gt.91) exit
      if (mth.eq.4.or.mth.ge.50) then
         e=0
         call gety1(e,enext,idis,y,ntape,a)
         if (mth.eq.4) then
            e4=enext
         else if (mth.eq.51) then
            thrinl=enext
            return
         else if (thrinl.eq.zero.or.enext.lt.thrinl) then
            thrinl=enext
         endif
      endif
      call tosend(ntape,0,0,a)
   enddo
   if (e4.gt.zero) thrinl=e4
   return
   end function thrinl

   subroutine terpgx(e1,g1,e2,g2,e,g,int,ethr)
   !--------------------------------------------------------------------
   ! Competitive width g(e) between the energies e1 and e2 of an
   ! unresolved table with the law int.  With g1=0 the width is zero
   ! below the threshold ethr of the inelastic scattering (no
   ! competition there) and linear from it, or from e1 when it is
   ! lower, to g2, whatever the law of the table (a logarithmic law
   ! cannot start from zero).  The same rule for reconr, purr and
   ! unresr.  Before, reconr was linear in all the interval, and purr
   ! and unresr took 1e-12 at e1 with the law of the table.  A width
   ! that the evaluation gives above zero below the threshold is used
   ! as given (egxlow: lowest energy, for a message)
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::int
   real(kr)::e1,g1,e2,g2,e,g,ethr
   ! internals
   real(kr)::e0
   real(kr),parameter::dn=0.99999e0_kr
   real(kr),parameter::zero=0

   if (g1.gt.zero.and.e1.lt.dn*ethr) then
      if (egxlow.le.zero.or.e1.lt.egxlow) egxlow=e1
   endif
   if (g2.gt.zero.and.e2.lt.dn*ethr) then
      if (egxlow.le.zero.or.e2.lt.egxlow) egxlow=e2
   endif
   if (int.ne.1.and.g1.le.zero.and.g2.gt.zero) then
      e0=max(e1,ethr)
      g=0
      if (e.ge.e2.and.e0.ge.e2) then
         g=g2
      else if (e.gt.e0) then
         g=g2*(e-e0)/(e2-e0)
      endif
   else
      call terp1(e1,g1,e2,g2,e,g,int)
   endif
   return
   end subroutine terpgx

   subroutine fndtmp(who,matd,temp,ntemp,nskip,ntape,a)
   !--------------------------------------------------------------------
   ! Find the requested temperatures of a material on a pendf tape
   ! with several of them (one material per temperature), as groupr:
   ! searched forward, accepted within 1 K + t/10000 (message with the
   ! difference); error stop when one is not on the tape or not in its
   ! order.  nskip(i) is the number of materials to skip before the one
   ! of temp(i).  The temperatures of the tape that are not requested
   ! are counted in a message.  The tape is left at the first material.
   ! For purr and unresr, which took the materials one after the other
   ! and gave them the requested temperatures without any check
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides error,mess,repoz
   ! externals
   character(*)::who
   integer::matd,ntemp,nskip(ntemp),ntape
   real(kr)::temp(ntemp),a(*)
   ! internals
   integer::it,n,nleft,nb,nw
   real(kr)::t
   character(60)::strng
   real(kr),parameter::small=1.e-3_kr

   call repoz(ntape)
   call tpidio(ntape,0,0,a,nb,nw)
   call findf(matd,1,451,ntape)
   it=1
   n=0
   nleft=0
   call contio(ntape,0,0,a,nb,nw)
   do while (math.eq.matd)
      ! temperature: first word of the record before the comments (the
      ! second one in endf-4, third in endf-5, fourth in endf-6)
      call contio(ntape,0,0,a,nb,nw)
      if (n1h.eq.0) then
         if (n2h.ne.0) call contio(ntape,0,0,a,nb,nw)
         call contio(ntape,0,0,a,nb,nw)
      endif
      t=c1h
      if (it.gt.ntemp) then
         nleft=nleft+1
      else if (abs(t-temp(it)).gt.1+temp(it)/10000) then
         n=n+1
         nleft=nleft+1
      else
         if (abs(t-temp(it)).gt.small) then
            write(strng,'(''t='',1p,e11.4,'' requested,'',e11.4,&
              &'' on the tape'')') temp(it),t
            call mess(who,strng,' ')
         endif
         nskip(it)=n
         n=0
         it=it+1
      endif
      call tomend(ntape,0,0,a)
      call contio(ntape,0,0,a,nb,nw)
   enddo
   if (it.le.ntemp) then
      write(strng,'(''unable to find mat='',i4,'' t='',1p,e12.4)')&
        matd,temp(it)
      call error(who,strng,&
        'not on the pendf tape or not in the order of the tape')
   endif
   if (nleft.gt.0) then
      write(strng,'(i4,'' temperatures of the pendf tape not'',&
        &'' requested'')') nleft
      call mess(who,strng,'they are not on the output tape')
   endif
   call repoz(ntape)
   call tpidio(ntape,0,0,a,nb,nw)
   call findf(matd,1,451,ntape)
   return
   end subroutine fndtmp

   subroutine skipmt(n,ntape,a)
   !--------------------------------------------------------------------
   ! Skip n materials of a tape positioned at the head card of one
   ! (DLA, IAEA, 28 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::n,ntape
   real(kr)::a(*)
   ! internals
   integer::i,nb,nw

   do i=1,n
      call contio(ntape,0,0,a,nb,nw)
      call tomend(ntape,0,0,a)
   enddo
   return
   end subroutine skipmt

   subroutine yldnod(n3,n6,matd,en,nen)
   !--------------------------------------------------------------------
   ! Energies of the yield tables of file 6 (every product of every
   ! section) and of the tabulated fission-neutron multiplicities of
   ! file 1 (mt452, 455, 456) on tape n6, inside the range of the
   ! cross section of their reaction in file 3 of tape n3 (from its
   ! last leading zero to its last energy): as a text tape holds them
   ! (eprt of util), with the two sides of a repeated energy and of a
   ! histogram point (one unit of the seventh digit away, as the steps
   ! of file 3), in ascending order, none repeated.
   ! They are made nodes of the grid of incident charged particles
   ! before its step is limited (lunion of reconr, unionx of acefc),
   ! so that the values of the evaluator are kept in the quantities
   ! that acer and groupr form on the grid (DLA).  The yields are not
   ! linearized.  The tapes are left where the search ended: the
   ! caller positions them again.  (DLA, IAEA, 26 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   integer::n3,n6,matd,nen
   real(kr),dimension(:),allocatable::en
   ! internals
   integer::nb,nw,mt,l,i,ik,nk,law,lnu,ldg
   real(kr)::e1(999),e2(999),ef1,ef2
   logical::lead
   real(kr),dimension(:),allocatable::a
   real(kr),parameter::big=1.e30_kr
   real(kr),parameter::zero=0

   nen=0
   if (allocated(en)) deallocate(en)
   allocate(en(2000))
   allocate(a(npage+50))
   e1=big
   e2=-1

   !--range of every section of file 3
   call findf(matd,1,451,n3)
   do
      call contio(n3,0,0,a,nb,nw)
      if (math.ne.matd) exit
      if (mfh.eq.0) cycle
      if (mfh.gt.3) exit
      if (mfh.lt.3) then
         call tofend(n3,0,0,a)
         cycle
      endif
      mt=mth
      call tab1io(n3,0,0,a,nb,nw)
      l=7+2*nint(a(5))
      lead=.true.
      if (mt.ge.1.and.mt.le.999) then
         e1(mt)=a(l)
         do
            do i=l,nw-1,2
               if (lead) then
                  if (a(i+1).eq.zero) then
                     e1(mt)=a(i)
                  else
                     lead=.false.
                  endif
               endif
               e2(mt)=a(i)
            enddo
            if (nb.eq.0) exit
            call moreio(n3,0,0,a,nb,nw)
            l=1
         enddo
      endif
      call tosend(n3,0,0,a)
   enddo
   ef1=min(e1(18),e1(19),e1(20),e1(21),e1(38))
   ef2=max(e2(18),e2(19),e2(20),e2(21),e2(38))

   !--multiplicities of file 1 and yields of file 6
   call findf(matd,1,451,n6)
   do
      call contio(n6,0,0,a,nb,nw)
      if (math.ne.matd) exit
      if (mfh.eq.0) cycle
      if (mfh.gt.6) exit
      if (mfh.eq.1) then
         if (mth.eq.452.or.mth.eq.455.or.mth.eq.456) then
            ldg=l1h
            lnu=l2h
            if (mth.eq.455.and.ldg.eq.0) then
               call listio(n6,0,0,a,nb,nw)
               do while (nb.ne.0)
                  call moreio(n6,0,0,a,nb,nw)
               enddo
            endif
            if (lnu.eq.2.and..not.(mth.eq.455.and.ldg.ne.0))&
              call ytabn(n6,a,ef1,ef2,en,nen,law)
         endif
         call tosend(n6,0,0,a)
      else if (mfh.eq.6) then
         mt=mth
         nk=n1h
         do ik=1,nk
            if (mt.ge.1.and.mt.le.999) then
               call ytabn(n6,a,e1(mt),e2(mt),en,nen,law)
            else
               call ytabn(n6,a,big,zero,en,nen,law)
            endif
            call skip6(n6,0,0,a,law)
         enddo
         call tosend(n6,0,0,a)
      else
         call tofend(n6,0,0,a)
      endif
   enddo
   deallocate(a)
   return
   end subroutine yldnod

   subroutine ytabn(nt,a,elo,ehi,en,nen,law)
   !--------------------------------------------------------------------
   ! Read the tab1 record at the current position of nt (a yield or a
   ! multiplicity; law = its l2) and add to the list en the energies
   ! that lie between elo and ehi.  (DLA, IAEA, 26 Dec 2026)
   !--------------------------------------------------------------------
   use util ! provides eprt,sigfig
   ! externals
   integer::nt,nen,law
   real(kr)::a(*),elo,ehi
   real(kr),dimension(:),allocatable::en
   ! internals
   integer::nb,nw,nr,l,i,ip,ir,j
   integer::nbt(50),jnt(50)
   real(kr)::x,xl
   logical::hist
   real(kr),parameter::small=1.e-9_kr

   call tab1io(nt,0,0,a,nb,nw)
   law=l2h
   nr=n1h
   if (nr.gt.50) nr=50
   do j=1,nr
      nbt(j)=nint(a(5+2*j))
      jnt(j)=nint(a(6+2*j))
   enddo
   l=7+2*n1h
   ip=0
   ir=1
   xl=-1
   do
      do i=l,nw-1,2
         ip=ip+1
         x=a(i)
         ! histogram law in the interval that ends or starts here
         do while (ir.lt.nr.and.ip.gt.nbt(ir))
            ir=ir+1
         enddo
         hist=jnt(ir).eq.1
         if (ir.lt.nr.and.ip.eq.nbt(ir)) hist=hist.or.jnt(ir+1).eq.1
         if (x.gt.elo*(1+small).and.x.lt.ehi*(1-small)) then
            if (abs(x-xl).le.small*x) then
               ! repeated energy: its two sides, one unit of the
               ! seventh digit away, as lunion and unionx shade the
               ! steps of file 3
               call yaddn(sigfig(x,7,-1),en,nen)
               call yaddn(sigfig(x,7,1),en,nen)
            else
               if (hist) call yaddn(sigfig(x,7,-1),en,nen)
               if (i+2.gt.nw-1) then
                  call yaddn(eprt(x,0),en,nen)
               else if (abs(a(i+2)-x).gt.small*x) then
                  call yaddn(eprt(x,0),en,nen)
               endif
            endif
         endif
         xl=x
      enddo
      if (nb.eq.0) exit
      call moreio(nt,0,0,a,nb,nw)
      l=1
   enddo
   return
   end subroutine ytabn

   subroutine yaddn(x,en,nen)
   !--------------------------------------------------------------------
   ! Add x to the ascending list en if it is not there.
   ! (DLA, IAEA, 26 Dec 2026)
   !--------------------------------------------------------------------
   ! externals
   real(kr)::x
   integer::nen
   real(kr),dimension(:),allocatable::en
   ! internals
   integer::lo,hi,m,i
   real(kr),dimension(:),allocatable::tmp
   real(kr),parameter::small=1.e-9_kr

   ! first index whose energy is not below x
   lo=1
   hi=nen+1
   do while (lo.lt.hi)
      m=(lo+hi)/2
      if (en(m).lt.x*(1-small)) then
         lo=m+1
      else
         hi=m
      endif
   enddo
   if (lo.le.nen) then
      if (abs(en(lo)-x).le.small*x) return
   endif
   if (nen.ge.size(en)) then
      allocate(tmp(2*size(en)))
      tmp(1:nen)=en(1:nen)
      call move_alloc(tmp,en)
   endif
   do i=nen,lo,-1
      en(i+1)=en(i)
   enddo
   en(lo)=x
   nen=nen+1
   return
   end subroutine yaddn

end module endf
