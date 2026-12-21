! *******************************************************
function getSpec(ip,s,r,d,e,g)
! ip: particle ID
! s: W index
! r: cut-off rigidity in GV
! d: atmospheric depth in g/cm2
! e: energy in MeV/n
! g: local geometry effect
! *******************************************************
   implicit real*8 (a-h, o-z)

   ! Only the electromagnetic secondaries are vendored (README); any other ID returns zero.
   getSpec=0.0
   if(ip.ge.31.and.ip.le.33) getSpec=getsecondary(ip-28,s,r,d,e) ! 3:electron, 4:positron, 5:photon

   return

end

! *******************************************************
function getFl(ip,s,r,d)  ! get Fl value, s:solar modulation potential, r:Cut off rigidity, d:depth
! *******************************************************
   implicit real*8 (a-h, o-z)
   parameter (npart=11) ! number of particle type, 0:neutron, 1:proton, 2:alpha, 3:electron, 4:positron, 5:photon, 6-11: Li-O
   parameter (nBdata=4) ! B(1) - B(4) : Fl= B(1)*(exp(-B(2)*d)-B(3)*exp(-B(4)*d))
   parameter (nAdata=10) ! A(1) - A(10) : Bmin = A(1)+A(2)*r+A(3)/(1+exp((r-A(4))/A(5))), Bmin = A(6)+A(7)*r+A(8)/(1+exp((r-A(9))/A(10)))
   parameter (nsor=2) ! solar minimum & maximum
   character chatmp1*1,chatmp5*5,ptag(3:5)*2
   real*8, save:: A(0:npart,nBdata,nAdata),B(nBdata)
   real*8, save:: spot(nsor),FL(nsor)
   integer*4, save:: ifirst
   data ifirst/0/
   data spot/0.0,150.0/
   data ptag/'EL','PO','PH'/

   if(ifirst.eq.0) then
      ifirst=1
      do i=3,5 ! electron, positron, photon: the only vendored particles
         open(unit=15,file='input/elemag/Rigid-Dep-'//ptag(i)//'.inp',status='old')
         read(15,'(a)') chatmp1
         do ib=1,nBdata
            read(15,1010) chatmp5,(A(i,ib,ia),ia=1,nAdata)
         enddo
         close(unit=15)
      enddo
   endif
1010 format(a5,30es13.5)

   do is=1,nsor ! solar minimum and maximum
      r1=r*getBestR(is,r,d,ip-2) ! high-altitude Rc correction; 1:electron, 2:positron, 3:photon
      do ib=1,nBdata
         if(is.eq.1) then ! solar minimum
            B(ib)=A(ip,ib,1)+A(ip,ib,2)*r1+A(ip,ib,3)/(1+exp((r1-A(ip,ib,4))/A(ip,ib,5)))
         else
            B(ib)=A(ip,ib,6)+A(ip,ib,7)*r1+A(ip,ib,8)/(1+exp((r1-A(ip,ib,9))/A(ip,ib,10)))
         endif
      enddo
      Fl(is)=B(1)*(exp(-B(2)*d)-B(3)*exp(-B(4)*d))
   enddo

   pow=getPow(ip,d,r) ! get Power index

   A2=(Fl(1)-Fl(2))/(getFFPfromW(spot(1))**pow-getFFPfromW(spot(2))**pow)
   A1=Fl(1)-A2*getFFPfromW(spot(1))**pow
   getFl=a1+a2*getFFPfromW(s)**pow

   return
end

! **********************************************************
function getFFPfromW(s) ! get FFP (MV) from W (sun spot number)
! **********************************************************
   implicit real*8 (a-h, o-z)
   if(s.ge.0) then
      getFFPfromW=370.0+3.0e-1*s**1.45 ! FFP in MV
   else
      getFFPfromW=370.0-3.0e-1*abs(s)**1.45 ! FFP in MV
   endif
   return
end

! *******************************************************
function getPow(ip,d,r)  ! get Power of solar modulation dependence, r:Cut off rigidity, d:depth
! *******************************************************
   implicit real*8 (a-h, o-z)
   parameter (npart=13) ! number of particle type, neutron, proton, alpha, photon, electron positron, mu+, mu-, Li-O
   parameter (nBdata=2) ! B(1) - B(4) : Pow = b1 + b2*d
   parameter (nAdata=5) ! A(1) - A(5) : B = A(1)+A(2)*r+A(3)/(1+exp((r-A(4))/A(5)))
   character chatmp1*1,ptag(3:5)*2
   real*8, save:: A(0:npart,nBdata,nAdata),B(nBdata)
   integer*4, save:: ifirst
   data ifirst/0/
   data ptag/'EL','PO','PH'/

   if(ifirst.eq.0) then
      ifirst=1
      do i=3,5 ! electron, positron, photon: the only vendored particles
         open(unit=15,file='input/elemag/solar-dep-'//ptag(i)//'.inp',status='old')
         read(15,'(a)') chatmp1
         do ib=1,nBdata
            read(15,*) (A(i,ib,ia),ia=1,nAdata)
         enddo
         close(unit=15)
      enddo
   endif

   do ib=1,nBdata
      b(ib)=a(ip,ib,1)+a(ip,ib,2)*r+a(ip,ib,3)/(1.0+exp((r-a(ip,ib,4))/a(ip,ib,5)))
   enddo

   getpow=b(1)+b(2)*d
   return
end



! **********************************************************
function getBestR(is,r,d,ip) ! get best Rc data for high-altitude correction
! **********************************************************
   parameter(nBdata=6)
   parameter(ndep=26)
   parameter(npart=3) ! high-altitude correction is necessary only for electron, positron, photon
   implicit real*8 (a-h, o-z)
   real*8, save:: A(0:npart,nBdata,ndep),B(nBdata)
   real*8, save:: dep(ndep)
   character chatmp1*1
   character pname(npart)*2

   data ifirst/0/
   data pname/'EL','PO','PH'/

   if(ifirst.eq.0) then
      a(:,:,:)=0.0
      do i=1,npart ! electron, positron, photon
         open(unit=15,file='input/elemag/bestR-'//pname(i)//'.inp',status='old')
         read(15,'(A)') chatmp1
         do id=1,ndep
            read(15,*) dep(id),(A(i,ib,id),ib=1,nBdata)
         enddo
         close(unit=15)
      enddo
      ifirst=1
   endif

   do id=1,ndep
      if(d.lt.dep(id)) exit
   enddo
   if(id.eq.1) then
      ratio=0.0
      id=2
   elseif(id.eq.ndep+1) then
      ratio=1.0
      id=ndep
   else
      ratio=(d-dep(id-1))/(dep(id)-dep(id-1))
   endif

   do ib=1,nBdata
      B(ib)=A(ip,ib,id-1)+(A(ip,ib,id)-A(ip,ib,id-1))*ratio
   enddo

   if(is.eq.1) then ! solar minimum
      getBestR=10**(b(1)+b(2)*r+b(3)/r)
   else
      getBestR=10**(b(4)+b(5)*r+b(6)/r)
   endif

   return

end



! **********************************************************
function getsecondary(ip,s,r1,d1,e) ! get secondary particle flux (/cm^2/s/MeV)
! **********************************************************
   parameter(nBdata=8)
   parameter(ndep=26)
   parameter(npart=11) ! proton, alpha, electron, positron, photon, Li, Be, B, C, N, O
   implicit real*8 (a-h, o-z)
   real*8, save:: A(nBdata,npart,ndep),B(nBdata)
   real*8, save:: dep(ndep)
   integer, save:: ifirst
   character chatmp1*1,ptag(3:5)*2

   data ifirst/0/
   data ptag/'EL','PO','PH'/

   r=max(1.0,r1) ! to get Fl, minimum Rc=1GV
   d=max(0.15,d1) ! secondary particle fluxes are the same for d < 0.15 g/cm2

   if(ifirst.eq.0) then
      do i=3,5 ! electron, positron, photon: the only vendored particles
         open(unit=15,file='input/elemag/fitting-lowspec-'//ptag(i)//'.inp',status='old')
         read(15,'(A)') chatmp1
         do id=1,ndep
            read(15,*) dep(id),(A(ib,i,id),ib=1,nBdata)
         enddo
         close(unit=15)
      enddo
      ifirst=1
   endif

   if(e.lt.1.0e-2) then  ! for lower energy, no output
      getsecondary=0.0
      return
   endif

   do id=1,ndep
      if(d.lt.dep(id)) exit
   enddo
   if(id.eq.1) then
      ratio=0.0
      id=2
   elseif(id.eq.ndep+1) then
      ratio=1.0
      id=ndep
   else
      ratio=(d-dep(id-1))/(dep(id)-dep(id-1))
   endif

   do ib=1,nBdata
      B(ib)=A(ib,ip,id-1)+(A(ib,ip,id)-A(ib,ip,id-1))*ratio
   enddo

   if(ip.eq.5) then ! photon
      getsecondary=getFl(ip,s,r,d)*(b(1)*e**b(2))*(1+b(3)*e**b(4))/(1+b(5)*e**b(6))/(1+exp(-b(7)*(log(e)+b(8))))
   else ! electron or positron
      getsecondary=getFl(ip,s,r,d)*(b(1)*e**b(2))/(1+b(3)*e**b(4))/(1+b(5)*e**b(6))
   endif

   return

end



! ******************************************************
function getr(cido,ckei) ! cido and ckei are center of ido&keido of each grid
! ******************************************************
   implicit real*8 (a-h, o-z)
   real*8, save:: cordata(181,361) ! maximum 1 deg step, +1 mean
   real*8, save:: dpido(181),dpkei(361) ! data point ido & keido
   character chatmp1*1
   integer*4, save:: mkei,mido
   real*8, save:: skei,sido
   integer*4, save:: ifirst
   data ifirst/0/

   if(ifirst.eq.0) then ! come to this routine first, so read input data
      ifirst=1
      open(unit=15,file='input/CORdata.inp',status='old')
      read(15,*) mkei,mido ! read step size
      read(15,*) chatmp1
      skei=360.0/(mkei-1)  ! keido step
      sido=180.0/(mido-1)  ! ido step
      read(15,*) (dpkei(ik),ik=mkei,1,-1) ! longitudes from 180 to -180 deg
      read(15,*) (dpido(id),id=mido,1,-1) ! latitudes from 90 to -90 deg
      do id=mido,1,-1 ! one row of Rc per latitude
         read(15,*) (cordata(id,ik),ik=mkei,1,-1)
      enddo
      close(unit=15)
   endif

! **** Determine Cut-off Rigidity ***********
   if(cido.lt.-90.0d0.or.cido.gt.90.0d0.or.ckei.lt.-180.0d0.or.ckei.gt.180.0d0) then
      getr=-1.0d0
      return
   endif
   id=max(1,min(mido-1,int((cido+90.0d0)/sido)+1))   ! lower latitude bin
   ik=max(1,min(mkei-1,int((ckei+180.0d0)/skei)+1))  ! lower longitude bin
   cor1=cordata(id,ik)*(dpido(id+1)-cido)/(dpido(id+1)-dpido(id))+cordata(id+1,ik)*(cido-dpido(id))/(dpido(id+1)-dpido(id))
   cor2=cordata(id,ik+1)*(dpido(id+1)-cido)/(dpido(id+1)-dpido(id))+cordata(id+1,ik+1)*(cido-dpido(id))/(dpido(id+1)-dpido(id))
   getr=cor1*(dpkei(ik+1)-ckei)/(dpkei(ik+1)-dpkei(ik))+cor2*(ckei-dpkei(ik))/(dpkei(ik+1)-dpkei(ik))

   return

end



! subroutines for getting angular distribution
function getSpecAng(ip,s,r,d,e,g,ang)
! ip: particle class, 5:elepos or 6:photon (the only vendored classes, which
!     need neither the ground-level muon/neutron nor the black-hole correction)
! s: W index
! r: cut-off rigidity in GV
! d: atmospheric depth in g/cm2
! e: energy in MeV/n, > 0 (the energy-integrated law is not vendored)
! g: local geometry effect
! ang: cos(theta)
   parameter(npart=6) ! number of particle type (1:neutron, 2:proton, 3:heavy ion, 4:muon, 5:electron&positron, 6:photon
   parameter(nsur=18)  ! number of surface, upto 52 km
   parameter(ncor=7)   ! number of cut-off ridigity upto 20 GV
   parameter(maxfit=8) ! number of parameters to express angular distribution
   parameter(mpeach=10) ! number of parameters to express energy dependence of each parameter
   parameter(ifour=4)  ! 4

   implicit real*8 (a-h, o-z)

   real*8, save:: ParaEdep(mpeach,maxfit,ncor,nsur,npart) ! parameter for expressing energy-differential energy dependence
   real*8, save:: depth(nsur) ! depth (g/cm2) for parameters
   real*8, save:: cor(ncor)   ! Rc (GV) for parameters
   real*8, save:: ParaAdep(maxfit,ifour) ! parameter for expressing angular distribution, 1-4 is for each depth & Rc condition
   real*8, save:: ratio1,ratio2 ! ratio must be saved
   real*8, save:: emin(npart),emax(npart) ! maximum energy
   character chatmp1*1
   character pname(npart)*6

   data pname/'neutro','proton','he---4','muon--','elepos','photon'/
   data emin/   1.0d-7,   1.0d0,   1.0d0,   1.0d1,  1.0d-1,  1.0d-2/      ! minimum energy
   data emax/    1.0d4,   1.0d4,   1.0d4,   1.0d5,   1.0d4,   1.0d4/      ! maximum energy
   data phimin/1.0e-3/ ! minimum value of phi

   data ifirst/0/
   data ipold/0/
   data sold/0.0/
   data rold/0.0/
   data dold/0.0/
   data eold/0.0/
   data gold/0.0/

   getSpecAng=1.0

! Read parameters
   if(ifirst.eq.0) then ! first time call this routine
      ifirst=1
      do ip1=5,npart ! elepos, photon: the only vendored classes
         open(15,file='input/angle/'//pname(ip1)//'.out',status='old')
         read(15,'(a1)') chatmp1
         do i=1,maxfit
            do is=1,nsur
               do ic=1,ncor
                  read(15,*) itmp,depth(is),cor(ic),(ParaEdep(ii,i,ic,is,ip1),ii=1,mpeach)
               enddo
            enddo
         enddo
         close(15)
      enddo
   endif

! check previous condition
   if(ip.eq.ipold.and.s.eq.sold.and.r.eq.rold.and.d.eq.dold.and.e.eq.eold.and.g.eq.gold) goto 10 ! same condition, need not determine parameter again
   ipold=ip
   sold=s
   rold=r
   dold=d
   eold=e
   gold=g
! Find depth
   do is=1,nsur
      if(d.lt.depth(is)) exit
   enddo
   if(is.eq.1) then
      ratio1=0.0
      is=2
   elseif(is.eq.nsur+1) then
      ratio1=1.0
      is=nsur
   else
      ratio1=(d-depth(is-1))/(depth(is)-depth(is-1))
   endif
! Find COR
   do ic=1,ncor
      if(r.lt.cor(ic)) exit
   enddo
   if(ic.eq.1) then
      ratio2=0.0
      ic=2
   elseif(ic.eq.ncor+1) then
      ratio2=1.0
      ic=ncor
   else
      ratio2=(r-cor(ic-1))/(cor(ic)-cor(ic-1))
   endif

   idx=0
   do is1=is-1,is
      do ic1=ic-1,ic
         idx=idx+1
         do i=1,maxfit
            ene=max(min(e,emax(ip)),emin(ip))
            ParaAdep(i,idx)=getParaAdep(i,ene,ParaEdep(1,i,ic1,is1,ip))
            if(i.eq.2.and.ParaAdep(1,idx)+ParaAdep(2,idx).lt.phimin) ParaAdep(2,idx)=-ParaAdep(1,idx)+min(ParaAdep(1,idx),phimin) ! avoid negative value at cos(theta)=-1.0
            if(i.eq.5.and.ParaAdep(4,idx)+ParaAdep(5,idx).lt.phimin) ParaAdep(5,idx)=-ParaAdep(4,idx)+min(ParaAdep(4,idx),phimin) ! avoid negative value at cos(theta)=1.0
         enddo
      enddo
   enddo

   do idx=1,ifour
      call adjustParaAdep(ParaAdep(1,idx)) ! integration value is adjusted to 1
   enddo

10 continue ! if all conditions are same, jump to here

   B1=funcAng(ang,ParaAdep(1,1))
   B2=funcAng(ang,ParaAdep(1,2))
   B3=funcAng(ang,ParaAdep(1,3))
   B4=funcAng(ang,ParaAdep(1,4))

   C1=B1+(B2-B1)*ratio2 ! Rc interpolation
   C2=B3+(B4-B3)*ratio2 ! Rc interpolation

   getSpecAng=C1+(C2-C1)*ratio1 ! Depth interpolation

   return
end

function getParaAdep(i,x,A)
! i: parameter index
! x: energy
! A: ParaEdep
   parameter(mpeach=10) ! number of parameters to express energy dependence of each parameter
   implicit real*8 (a-h, o-z)
   dimension A(mpeach)

   a4=max(0.01,a(4))
   a7=max(0.01,a(7))
   a10=max(0.01,a(10))

   getParaAdep=a(1)+a(2)/(1+exp((a(3)-log10(x))/a4))+a(5)/(1+exp((a(6)-log10(x))/a7))+a(8)/(1+exp((a(9)-log10(x))/a10))

   if(i.eq.3.or.i.eq.6) getParaAdep=10.0**getParaAdep       ! a(3) & a(6) are determined by log10 fit
   if(i.eq.7) getParaAdep=max(0.1d0,min(1.0d0,getParaAdep)) ! a(7) should be 0.1 < a7 1.0
   if(i.eq.1.or.i.eq.4.or.i.eq.8) getParaAdep=max(0.0d0,getParaAdep)  ! a(1), a(4) & a(8) should be positive

   return

end

subroutine AdjustParaAdep(A)
   parameter (maxfit=8)
   implicit real*8 (a-h, o-z)
   dimension A(maxfit)
   data one/1.0d0/
   data atlow/-0.05/  ! lower threshold angle for 90 degree interpolation
   data athig/ 0.05/  ! higher threshold angle for 90 degree interpolation

   sum1=max(0.0,getint(abs(atlow),one,a(1),a(2),a(3)))                        ! -1.0 to atlow
   sum2=max(0.0,(funcAng(atlow,a(1))+funcAng(athig,a(1)))*0.5*(athig-atlow)) ! atlow to athig
   sum3=max(0.0,getint(athig,a(7),a(4),a(5),a(6)))                           ! athig to a(7)
   if(a(7).lt.one) then
      sum4=max(0.0,(funcAng(a(7),a(1))+funcAng(one,a(1)))*0.5*(one-a(7)))           ! a(7) to 1.0
   else
      sum4=0.0
   endif
   sum=max(1.0e-20,(sum1+sum2+sum3+sum4)*2.0*acos(-1.0))

   A(1)=A(1)/sum
   A(2)=A(2)/sum
   A(4)=A(4)/sum
   A(5)=A(5)/sum
   A(8)=A(8)/sum

   return
end

function getint(x0,x1,a1,a2,a3)
   implicit real*8 (a-h,o-z)
   getint=a1*(x1-x0)+a2*(x1**(a3+1)-x0**(a3+1))/(a3+1)
   return
end

function funcAng(x,a)
   parameter (maxfit=8)
   implicit real*8 (a-h, o-z)
   dimension A(maxfit)
   data atlow/-0.05/  ! lower threshold angle for 90 degree interpolation
   data athig/ 0.05/  ! higher threshold angle for 90 degree interpolation

   if(x.le.atlow) then ! backward
      funcAng=a(1)+a(2)*abs(x)**a(3)
   elseif(x.lt.athig) then ! intermediate
      tmp1=a(1)+a(2)*abs(atlow)**a(3)
      tmp2=a(4)+a(5)*athig**a(6)
      funcAng=tmp1+(tmp2-tmp1)*(x-atlow)/(athig-atlow) ! simply interpolate
   elseif(x.le.a(7)) then ! forward
      funcAng=a(4)+a(5)*x**a(6)
   else ! after peak
      tmp1=a(4)+a(5)*a(7)**a(6)
      tmp2=a(8)
      funcAng=tmp1+(tmp2-tmp1)*(x-a(7))/(1.0d0-a(7))
   endif

   return
end

function getHP(iy0,im0,id0,ic) ! get solar W index from the bundled daily table
!   ic=1: daily neutron-monitor data
!   ic=3: suspected ground-level event (encoded offset removed)
!   ic=4: no data for the requested year/date (the annual Usoskin fallback is not vendored)
!   ic=5: invalid calendar date
!   ic=6: table I/O or format error
   implicit real*8 (a-h, o-z)
   integer, parameter:: nmonth=12, nday=31
   integer, parameter:: iymin=1500, iymax=2500
   real*8, parameter:: missing=-1.0d30
   integer iy0,im0,id0,ic
   integer iy,im,id,ios,itmp1,itmp2,maxday
   integer, save:: iystart=0,iyend=-1
   integer, dimension(12):: days_in_month
   real*8, save:: FFP(iymin:iymax,nmonth,nday)
   logical, save:: initialized=.false.,tables_ok=.false.
   logical leap_year

   getHP=0.0d0

   if(.not.initialized) then
      FFP=missing
      tables_ok=.false.

      open(unit=15,file='input/FFPtable.day',status='old',action='read',iostat=ios)
      if(ios.ne.0) goto 900
      read(15,*,iostat=ios) iystart,iyend
      if(ios.ne.0.or.iystart.lt.iymin.or.iyend.gt.iymax.or.iystart.gt.iyend) goto 900
      do im=1,nmonth
         do id=1,nday
            read(15,*,iostat=ios) itmp1,itmp2,(FFP(iy,im,id),iy=iystart,iyend)
            if(ios.ne.0.or.itmp1.ne.im.or.itmp2.ne.id) goto 900
         enddo
      enddo
      tables_ok=.true.
900   continue
      close(unit=15,iostat=ios)
      initialized=.true.
   endif

   if(.not.tables_ok) then
      ic=6
      return
   endif

! ****** Validate the calendar date **************
   if(iy0.lt.1.or.im0.lt.1.or.im0.gt.nmonth) then
      ic=5
      return
   endif
   leap_year=(mod(iy0,4).eq.0.and.mod(iy0,100).ne.0).or.mod(iy0,400).eq.0
   days_in_month=(/31,28,31,30,31,30,31,31,30,31,30,31/)
   if(leap_year) days_in_month(2)=29
   maxday=days_in_month(im0)
   if(id0.lt.1.or.id0.gt.maxday) then
      ic=5
      return
   endif

   if(iy0.lt.iymin.or.iy0.gt.iymax) then
      ic=4
      return
   endif

! ****** Daily neutron-monitor data *************
   if(iy0.ge.iystart.and.iy0.le.iyend) then
      if(FFP(iy0,im0,id0).gt.-99.0d0) then
         getHP=FFP(iy0,im0,id0)
         if(getHP.gt.1000.0d0) then
            ic=3
            getHP=getHP-10000.0d0
         else
            ic=1
         endif
         return
      endif
   endif

! ****** No data **************************
   ic=4
   getHP=0.0d0
   return
end
