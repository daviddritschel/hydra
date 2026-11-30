!######################################################################
!  Finds balanced fields given only the total PV in qq_init.r8 or
!  the PV anomaly in q1.r4 & q2.r4, using first-order delta-gamma
!  balance in which delta_t and gamma_t are set to zero to diagnose
!  all fields. Here, delta is the velocity divergence while gamma is
!  the acceleration divergence.

!  This routine can be used for both initialisation and post-processing.

!  Adapted to two layers on 12 November 2026 by D G Dritschel @ Kyoto
!######################################################################

program dgbal

 !Import spectral module, constants and parameters:
use spectral

implicit none

 !Global commons (to this program):

 !Physical fields (PV, delta, gamma, thickness and relative vorticity):
double precision:: q1(ng,nt),q2(ng,nt)
double precision:: d1(ng,nt),d2(ng,nt)
double precision:: g1(ng,nt),g2(ng,nt)
double precision:: h1(ng,nt),h2(ng,nt)
double precision:: z1(ng,nt),z2(ng,nt)

 !Physical velocity field:
double precision:: u1(ng,nt),u2(ng,nt)
double precision:: v1(ng,nt),v2(ng,nt)

 !Spectral fields (delta and gamma):
double precision:: ds1(ng,nt),ds2(ng,nt)
double precision:: gs1(ng,nt),gs2(ng,nt)

 !Bottom topography and associated spectral fields (if used):
double precision,allocatable,dimension(:,:):: bb,tsds,tsgs

 !Other quantities:
double precision:: ekin,epot,etot,angm,t
real:: qqr4(ng,nt),tr4
integer:: iopt,loop,iread,i

 !---------------------------------------------------------------------
 !Initialise inversion constants and arrays:
call init_spectral

 !If fixed topography is present, allocate memory and read in its form:
if (topogr) then
  allocate(bb(ng,nt),tsds(ng,nt),tsgs(ng,nt))   
  open(11,file='bb_init.r8',form='unformatted',&
        access='direct',status='old',recl=2*nbytes)
  read(11,rec=1) t,bb
  close(11)
  !Store its contribution to the gamma and delta source terms:
  tsgs=csq1*bb
  call forfft(ng,nt,tsgs,trig,factors)
  call laplace(tsgs,tsds)
  call revfft(ng,nt,tsds,trig,factors)
endif

write(*,*) ' Choose one of the following options:'
write(*,*)
write(*,*) ' (0) initialise from data in qq_init.r8'
write(*,*) ' (1) post-process from data in q1.r4 & q2.r4'
write(*,*)
write(*,*) ' Option?'
read(*,*) iopt
write(*,*)

if (iopt .eq. 0) then
   !Only find balance at t = 0 to initialise; read total PV:
  open(11,file='qq_init.r8',form='unformatted', &
        access='direct',status='old',recl=2*nbytes)
  read(11,rec=1) t,q1
  read(11,rec=2) t,q2
  close(11)
  
   !Find balanced fields:
  call balance

   !Save initial (total) PV:
  open(11,file='qq_init.r8',form='unformatted', &
        access='direct',status='replace',recl=2*nbytes)
  write(11,rec=1) zero,q1
  write(11,rec=2) zero,q2
  close(11)
   !Note, the PV is modified by an overall constant offset due to the
   !mathematical requirement that the domain integral of the relative
   !vorticity be zero: see main_invert in spectral.f90.

   !Save initial velocity divergence:
  open(11,file='dd_init.r8',form='unformatted', &
        access='direct',status='replace',recl=2*nbytes)
  write(11,rec=1) zero,d1
  write(11,rec=2) zero,d2
  close(11)

   !Save initial acceleration divergence:
  open(11,file='gg_init.r8',form='unformatted', &
        access='direct',status='replace',recl=2*nbytes)
  write(11,rec=1) zero,g1
  write(11,rec=2) zero,g2
  close(11)

   !Save initial dimensionless height anomaly:
  open(11,file='hh_init.r8',form='unformatted', &
        access='direct',status='replace',recl=2*nbytes)
  write(11,rec=1) zero,h1
  write(11,rec=2) zero,h2
  close(11)

   !Save initial relative vorticity:
  open(11,file='zz_init.r8',form='unformatted', &
        access='direct',status='replace',recl=2*nbytes)
  write(11,rec=1) zero,z1
  write(11,rec=2) zero,z2
  close(11)

  write(*,*)
  write(*,*) ' The balanced fields are available in xx_init.r8 where'
  write(*,*) ' xx = qq, dd, gg, hh or zz.'
  write(*,*)
  
else
   !Process all times using only the PV anomaly in q1.r4 & q2.r4:
  open(30,file='evolution/q1.r4',form='unformatted', &
        access='direct',status='old',recl=nbytes)
  open(40,file='evolution/q2.r4',form='unformatted', &
        access='direct',status='old',recl=nbytes)

  open(31,file='evolution/bq1.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)
  open(41,file='evolution/bq2.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)

  open(32,file='evolution/bd1.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)
  open(42,file='evolution/bd2.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)

  open(33,file='evolution/bh1.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)
  open(43,file='evolution/bh2.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)

  open(34,file='evolution/bg1.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)
  open(44,file='evolution/bg2.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)

  open(35,file='evolution/bz1.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)
  open(45,file='evolution/bz2.r4',form='unformatted', &
        access='direct',status='replace',recl=nbytes)

  open(51,file='evolution/becomp.asc',status='replace')

   !Read data at all available times and balance:
  loop=0
  do
    loop=loop+1
    iread=0
     !Read the PV anomaly from q1.r4 & q2.r4:
    read(30,rec=loop,iostat=iread) tr4,qqr4
    if (iread .ne. 0) exit
    q1=dble(qqr4)
    t=dble(tr4)

    read(40,rec=loop,iostat=iread) tr4,qqr4
    if (iread .ne. 0) exit
    q2=dble(qqr4)
    t=dble(tr4)

     !Define total PV by adding f:
    do i=1,nt
      q1(:,i)=q1(:,i)+cof
      q2(:,i)=q2(:,i)+cof
    enddo

     !Balance using only the PV anomaly at time t = t:
    write(*,'(a,f9.2)') ' *** Processing t = ',t
    call balance

     !Redefine PV anomaly by subtracting f for output:
    do i=1,nt
      q1(:,i)=q1(:,i)-cof
      q2(:,i)=q2(:,i)-cof
    enddo

     !Write data:
    write(31,rec=loop) tr4,real(q1)
    write(41,rec=loop) tr4,real(q2)

    write(32,rec=loop) tr4,real(d1)
    write(42,rec=loop) tr4,real(d2)

    write(33,rec=loop) tr4,real(h1)
    write(43,rec=loop) tr4,real(h2)

    write(34,rec=loop) tr4,real(g1)
    write(44,rec=loop) tr4,real(g2)

    write(35,rec=loop) tr4,real(z1)
    write(45,rec=loop) tr4,real(z2)

     !Write balanced energy components and angular momentum:
    write(51,'(f13.6,4(1x,f16.9))') t,ekin,epot,etot,angm
  enddo

  close(30)
  close(40)
  close(31)
  close(41)
  close(32)
  close(42)
  close(33)
  close(43)
  close(34)
  close(44)
  close(35)
  close(45)
  close(51)

  write(*,*)
  write(*,*) ' The balanced fields are available in evolution/bxx.r4'
  write(*,*) ' where xx = q1, q2, d1, d2, h1, h2, g1, g2, z1 & z2.'
  write(*,*)
  write(*,*) ' Also, becomp.asc contains the energy components.'
  write(*,*)

endif


 !Internal subroutine definitions (inherit global variables):

contains

!=======================================================================

subroutine balance
 !Given the *total* PV in q1 & q2, this routine finds all the other
 !fields by requiring delta_t = gamma_t = 0.
  
implicit none

 !Local parameters and variables:

double precision,parameter:: tole=1.d-14
 !tole: relative energy norm error in successive iterates when finding
 !      dj, gj, hj, uj & vj from qj(for j = 1 & 2). The energy norm is
 !      <du1^2+dv1^2+c_1^2*dh1^2> + (rho_2/rho_1)*(H_2/H_1)*
 !      <du2^2+dv2^2+c_2^2*dh2^2>
 !      where <:> means a horizontal domain average and (duj,dvj,dhj)
 !      is the difference from the previous guess.

double precision,parameter:: wgt=0.5d0, wgtc=1.d0-wgt
 !wgt: relaxation parameter used to speed convergence (wgt near 1 fails)

 !Divergent part of the velocity field:
double precision:: ud1(ng,nt),ud2(ng,nt)
double precision:: vd1(ng,nt),vd2(ng,nt)

 !Mode values of the height anomaly:
double precision:: hm1(ng,nt),hm2(ng,nt)

 !Previous guesses needed to compute the energy norm:
double precision:: h1o(ng,nt),h2o(ng,nt)
double precision:: u1o(ng,nt),u2o(ng,nt)
double precision:: v1o(ng,nt),v2o(ng,nt)

 !Spectral nonlinear delta & gamma tendencies
double precision:: sds1(ng,nt),sds2(ng,nt)
double precision:: sgs1(ng,nt),sgs2(ng,nt)

 !Work arrays:
double precision:: wka(ng,nt),wkb(ng,nt),wkc(ng,nt),wkd(ng,nt)

 !Other quantities:
double precision:: enorm
integer:: i,m
logical:: first

 !----------------------------------------------------------------------
 !Start with zero divergence and acceleration divergence:
ds1=zero
ds2=zero
gs1=zero
gs2=zero

 !Initialise guesses for hj, uj & vj:
h1=zero
h2=zero
u1=zero
u2=zero
v1=zero
v2=zero

 !Start with zeta = q - f in both layers since h = 0 initially:
do i=1,nt
  z1(:,i)=q1(:,i)-cof
  z2(:,i)=q2(:,i)-cof
enddo

 !Remove global average:
z1=z1-average(z1)
z2=z2-average(z2)

 !Convert to semi-spectral space for use in the loop below
call forfft(ng,nt,z1,trig,factors)
call forfft(ng,nt,z2,trig,factors)
 !Note, z1 & z2 will be redefined during the iteration.

!>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
 !Iteratively solve for hj, uj & vj (initial guess for dj = gj = 0):

 !Energy norm error (must be > tole to start):
enorm=one
first=.true.
do while (enorm .gt. tole)
   !Save previous fields to be able to compute error below:
  h1o=h1
  h2o=h2
  u1o=u1
  u2o=u2
  v1o=v1
  v2o=v2

   !-------------------------------------------------------------------
   !Solve for h1 & h2 in mode space, where the equations are decoupled.

  if (first) then
     !On the first iteration, h1 = h2 = 0 so there is nothing to do here:
    first=.false.
  else
     !All subsequent iterations. Now h1 & h2 are non-zero.   
     !Convert layer fields h1 & h2 to semi-spectral space:
    call forfft(ng,nt,h1,trig,factors)
    call forfft(ng,nt,h2,trig,factors)
  endif

   !Form source terms S_1 & S_2 to solve the system of equations
   !   f^2*h_1 - Lap(c_1^2*h_1+(rho_2/rho_1)*c_2^2*h_2) = S_1
   !   f^2*h_2 - Lap(c_1^2*h_1+c_2^2*h_2)               = S_2

   !Compute S_1 & S_2 from the definitions of gamma_1 & gamma_2
   !and store in h1 & h2 temporarily (note, here gs1 = gs2 = 0):
  do m=1,nt
    h1(:,m)=bet*u1(:,m)-cof*(z1(:,m)-cof*h1(:,m))
    h2(:,m)=bet*u2(:,m)-cof*(z2(:,m)-cof*h2(:,m))
  enddo

   !Mode 1:
  wka=h1*vm11+h2*vm12
  call helm1(wka,hm1,wkb)
   !Solves f^2*h_1 - \tilde{c}_1^2*Lap(h_1) = wka, where h_1 is h for mode 1
   !The solution is stored in hm1.
  
   !Mode 2:
  wka=h1*vm21+h2*vm22
  call helm2(wka,hm2,wkb)
   !Solves f^2*h_2 - \tilde{c}_2^2*Lap(h_2) = wka, where h_2 is h for mode 2
   !The solution is stored in hm2.

   !Return h1 & h2 to layers as semi-spectral arrays, then physical ones:
  h1=hm1*vt11+hm2*vt12
  call revfft(ng,nt,h1,trig,factors) 
  h2=hm1*vt21+hm2*vt22
  call revfft(ng,nt,h2,trig,factors) 

   !---------------------------------------------------------------
   !With new guesses for h1 & g2, correct average PV:
  wkc=one+h1
  wka=q1*wkc
  q1=q1-average(wka)

  wkd=one+h2
  wkb=q2*wkd
  q2=q2-average(wkb)

   !Compute relative vorticity (now guaranteed to have zero average):
  do i=1,nt
    z1(:,i)=q1(:,i)*wkc(:,i)-cof
    z2(:,i)=q2(:,i)*wkd(:,i)-cof
  enddo

   !Compute non-divergent velocity field (as here ds1 = ds2 = 0):

   !==>  Layer 1  <==!

   !Convert the relative vorticity to semi-spectral space and de-alias:
  call dealias(z1)

   !Invert Laplace's operator on relative vorticity (z1):
  call laplinv(z1,wka,wkb)
   !Here the streamfunction is wka while d(wka)/dlat = wkb.

   !Compute d(wka)/dlon = wkc:
  call deriv(ng,nt,rk,wka,wkc)

   !Define velocity in semi-spectral space:
  do m=1,nt
    u1(:,m)=-wkb(:,m)
    v1(:,m)=clati*wkc(:,m)
  enddo

   !Return to physical space:
  call revfft(ng,nt,u1,trig,factors)
  call revfft(ng,nt,v1,trig,factors)

   !==>  Layer 2  <==!

   !Convert the relative vorticity to semi-spectral space and de-alias:
  call dealias(z2)

   !Invert Laplace's operator on relative vorticity (z2):
  call laplinv(z2,wka,wkb)
   !Here the streamfunction is wka while d(wka)/dlat = wkb.

   !Compute d(wka)/dlon = wkc:
  call deriv(ng,nt,rk,wka,wkc)

   !Define velocity in semi-spectral space:
  do m=1,nt
    u2(:,m)=-wkb(:,m)
    v2(:,m)=+clati*wkc(:,m)
  enddo

   !Return to physical space:
  call revfft(ng,nt,u2,trig,factors)
  call revfft(ng,nt,v2,trig,factors)

   !Compute relative error (measured by the energy norm):
  wka=        (u1-u1o)**2+(v1-v1o)**2+csq1*(h1-h1o)**2 &
       +mrat*((u2-u2o)**2+(v2-v2o)**2+csq2*(h2-h2o)**2)
  wkb=u1**2+v1**2+csq1*h1**2+mrat*(u2**2+v2**2+csq2*h2**2)
  enorm=sqrt(average(wka)/(average(wkb)+small))
   !Small = 1.d-12 is added to avoid dividing by zero for a rest state

   !Employ relaxation to improve convergence:
  h1=wgt*h1+wgtc*h1o
  h2=wgt*h2+wgtc*h2o

  u1=wgt*u1+wgtc*u1o
  u2=wgt*u2+wgtc*u2o

  v1=wgt*v1+wgtc*v1o
  v2=wgt*v2+wgtc*v2o

enddo
!<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
 !Passing this, we have converged.

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
 !Iterate to find all the balanced fields, including delta & gamma:
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

 !Energy norm error (must be > tole to start):
enorm=one
!>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
do while (enorm .gt. tole)
   !Save previous fields to be able to compute error below:
  h1o=h1
  h2o=h2
  u1o=u1
  u2o=u2
  v1o=v1
  v2o=v2

   !Return vorticity to physical space for use in next call:
  call revfft(ng,nt,z1,trig,factors)
  call revfft(ng,nt,z2,trig,factors)

   !Compute nonlinear source terms for delta and gamma:
  call source(sds1,sds2,sgs1,sgs2)

   !Solve for delta in mode space after projection:
   !Mode 1:
  wka=sgs1*vm11+sgs2*vm12
  call helm1(wka,wkc,wkb) !wkb is not used
   !Solves f^2*d_1 - \tilde{c}_1^2*Lap(d_1) = sgs1,
   !where d_1 is delta for mode 1; the solution is stored in wkc.
   !ctsq1 = \tilde{c}_1^2 in parameters.f90

   !Mode 2:
  wka=sgs1*vm21+sgs2*vm22
  call helm2(wka,wkd,wkb) !wkb is not used
   !Solves f^2*d_2 - \tilde{c}_2^2*Lap(d_2) = sgs2,
   !where d_2 is delta for mode 2; the solution is stored in wkd.
   !ctsq2 = \tilde{c}_2^2 in parameters.f90

   !Return modes wkc & wkd to layers as the semi-spectral arrays ds1 & ds2:
  ds1=wkc*vt11+wkd*vt12
  ds2=wkc*vt21+wkd*vt22

   !gamma is just the negative of the divergence source term:
  gs1=-sds1
  gs2=-sds2

   !-----------------------------------------------------
   !Compute divergent part of the velocity field (ud,vd):

   !Invert Laplace's operator on the divergence (ds) in both layers:
  call laplinv(ds1,wka,vd1)
  call laplinv(ds2,wkb,vd2)
   !Here the divergence potential is wka or wkb, and its latitudinal
   !derivative is vd1 or vd2, the divergent meridional velocity
   !(all in semi-spectral space)

   !Compute divergent zonal velocity ud in both layers:
  call deriv(ng,nt,rk,wka,ud1)
  call deriv(ng,nt,rk,wkb,ud2)
  do m=1,nt
    ud1(:,m)=clati*ud1(:,m)
    ud2(:,m)=clati*ud2(:,m)
  enddo
   !clati = 1/r, where r = cos(lat)

   !-------------------------------------------------------
   !Correct average PV by enforcing zero average vorticity:
  wka=q1*(one+h1)
  q1=q1-average(wka)

  wka=q2*(one+h2)
  q2=q2-average(wka)

   !Compute relative vorticity (now guaranteed to have zero average):
  do i=1,nt
    z1(:,i)=q1(:,i)*(one+h1(:,i))-cof
    z2(:,i)=q2(:,i)*(one+h2(:,i))-cof
  enddo

   !-------------------------------------------------------------
   !Complete calculation of zonal and meridional velocity, u & v,
   !and set up rhs for inversion of dimensionless height anomaly:

   !::::::::::::::::::::::::::::::::::::::::::::::::::::::
   !Layer 1:
  
   !Convert the relative vorticity to semi-spectral space and de-alias:
  call dealias(z1)

   !Invert Laplace's operator on relative vorticity:
  call laplinv(z1,wka,wkb)
   !Here the streamfunction is wka while d(wka)/dlat = wkb.

   !Compute d(wka)/dlon = wkc:
  call deriv(ng,nt,rk,wka,wkc)

   !Convert h1 to semi-spectral space:
  call forfft(ng,nt,h1,trig,factors)

  do m=1,nt
    u1(:,m)=ud1(:,m)-wkb(:,m)
    v1(:,m)=vd1(:,m)+clati*wkc(:,m)
    h1(:,m)=gs1(:,m)+bet*u1(:,m)-cof*(z1(:,m)-cof*h1(:,m))
  enddo
   !All the terms in this loop are semi-spectral. Note, we will solve
   !f^2*h_1 - Lap(c_1^2*h_1+(rho_2/rho_1)*c_2^2*h_2) = h1, which follows
   !from the definition of gamma_1.

   !::::::::::::::::::::::::::::::::::::::::::::::::::::::
   !Layer 2:
  
   !Convert the relative vorticity to semi-spectral space and de-alias:
  call dealias(z2)
  
   !Invert Laplace's operator on relative vorticity:
  call laplinv(z2,wka,wkb)
   !Here the streamfunction is wka while d(wka)/dlat = wkb.

   !Compute d(wka)/dlon = wkc:
  call deriv(ng,nt,rk,wka,wkc)

   !Convert h2 to semi-spectral space:
  call forfft(ng,nt,h2,trig,factors)

  do m=1,nt
    u2(:,m)=ud2(:,m)-wkb(:,m)
    v2(:,m)=vd2(:,m)+clati*wkc(:,m)
    h2(:,m)=gs2(:,m)+bet*u2(:,m)-cof*(z2(:,m)-cof*h2(:,m))
  enddo
   !All the terms in this loop are semi-spectral. Note, we will solve
   !f^2*h_2 - Lap(c_1^2*h_1+c_2^2*h_2) = h2, which follows from
   !the definition of gamma_2.

   !-------------------------------------------------------------------
   !Solve for h1 & h2 in mode space, where the equations are decoupled.

   !Mode 1:
  wka=h1*vm11+h2*vm12
  call helm1(wka,hm1,wkb)
   !Solves f^2*h_1 - \tilde{c}_1^2*Lap(h_1) = wka, where h_1 is h for mode 1
   !The solution is stored in hm1.
  
   !Mode 2:
  wka=h1*vm21+h2*vm22
  call helm2(wka,hm2,wkb)
   !Solves f^2*h_2 - \tilde{c}_2^2*Lap(h_2) = wka, where h_2 is h for mode 2
   !The solution is stored in hm2.

   !Return h1 & h2 to layers as semi-spectral arrays, then physical ones:
  h1=hm1*vt11+hm2*vt12
  call revfft(ng,nt,h1,trig,factors) 
  h2=hm1*vt21+hm2*vt22
  call revfft(ng,nt,h2,trig,factors) 

   !Return semi-spectral velocity field to physical space:
  call revfft(ng,nt,u1,trig,factors)
  call revfft(ng,nt,u2,trig,factors)

  call revfft(ng,nt,v1,trig,factors)
  call revfft(ng,nt,v2,trig,factors)

   !Compute relative error (measured by the energy norm):
  wka=        (u1-u1o)**2+(v1-v1o)**2+csq1*(h1-h1o)**2 &
       +mrat*((u2-u2o)**2+(v2-v2o)**2+csq2*(h2-h2o)**2)
  wkb=u1**2+v1**2+csq1*h1**2+mrat*(u2**2+v2**2+csq2*h2**2)
  enorm=sqrt(average(wka)/(average(wkb)+small))
   !Small = 1.d-12 is added to avoid dividing by zero for a rest state
  
   !Employ relaxation to improve convergence:
  h1=wgt*h1+wgtc*h1o
  h2=wgt*h2+wgtc*h2o

  u1=wgt*u1+wgtc*u1o
  u2=wgt*u2+wgtc*u2o

  v1=wgt*v1+wgtc*v1o
  v2=wgt*v2+wgtc*v2o

enddo
!<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
 !Passing this, we have converged.

 !Return zeta, delta and gamma to physical space:
call revfft(ng,nt,z1,trig,factors)
call revfft(ng,nt,z2,trig,factors)

d1=ds1
call revfft(ng,nt,d1,trig,factors)
d2=ds2
call revfft(ng,nt,d2,trig,factors)

g1=gs1
call revfft(ng,nt,g1,trig,factors)
g2=gs2
call revfft(ng,nt,g2,trig,factors)

 !Compute energy components, divided by rho_1*H where H = H_1+H_2:
wka=hbar1*(one+h1) !Physical thickness of layer 1
wkb=hbar2*(one+h2) !Physical thickness of layer 2
 !*** Do not re-use wka & wkb ***

 !Kinetic energy:
wkc=wka*(u1**2+v1**2)+denrat*wkb*(u2**2+v2**2) !kinetic energy density
ekin=twopi*average(wkc)
 !This is the area integral of the kinetic energy density
 !denrat = rho_2/rho_1 (see constants.f90)

 !Potential energy:
if (topogr) then
   wkc=hbar1*bb+wka !Physical height of the top of layer 1
   wkc=wka*(two*wkc-wka)+denrat*wkb*(two*wkc+wkb)-dape
else
   wkc=wka**2+denrat*wkb*(two*wka+wkb)-dape
endif
epot=twopi*gravity*average(wkc)
 !wkc: potential energy density
 !dape = hbar_1**2+(rho_2/rho_1)*hbar_2*(2*hbar_1+hbar_2): ensures that 
 !       a state of rest has zero potential energy (see constants.f90)
 !*** wka & wkb are now free to re-use ***

 !Total energy (sum of the above):
etot=ekin+epot

 !Compute angular momentum:
do i=1,nt
  wka(:,i)=clat*((one+h1(:,i))*u1(:,i)+omega*clat*h1(:,i))
  wkb(:,i)=clat*((one+h2(:,i))*u2(:,i)+omega*clat*h2(:,i))
enddo
 !wka & wkb: angular momentum densities in layers 1 and 2
 !Omega = planetary rotation rate (= 2*pi, see constants.f90)
wkc=wka+denrat*wkb
angm=fourpi*average(wkc)

return
end subroutine balance

!=======================================================================

subroutine source(sds1,sds2,sgs1,sgs2)

! Gets the nonlinear parts of the source terms (sds,sgs) for divergence
! and acceleration divergence (ds,gs) --- all in semi-spectral space
! and for each *layer*. See further comments in caps/evolution.f90.

! The semi-spectral fields ds1, ds2, gs1 & gs2 are spectrally truncated.
! Note, h, u, v & z obtained by main_invert before calling this routine
! are also spectrally truncated. These variables are globally available.

implicit none

 !Passed variables:
double precision:: sds1(ng,nt),sds2(ng,nt),sgs1(ng,nt),sgs2(ng,nt)

 !Local variables:
double precision:: wka(ng,nt),wkb(ng,nt),wkc(ng,nt),wkd(ng,nt)
double precision:: wke(ng,nt),wkf(ng,nt),wkg(ng,nt),wkh(ng,nt)
double precision:: om1(ng,nt),om2(ng,nt)
double precision:: usq1(ng,nt),usq2(ng,nt)
double precision:: d1(ng,nt),d2(ng,nt),rhs(ng),avgval
integer:: i

!--------------------------------------------------------------
 !First define Omega = u/r (where r = cos(lat)) for each layer:
do i=1,nt
  om1(:,i)=clati*u1(:,i)
  om2(:,i)=clati*u2(:,i)
enddo
 !*** Do not re-use om1 & om2 below ***

!---------------------------------------------------------------
 !delta source (can be computed in each layer independently):

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Obtain delta source for layer 1 (sds1):

 !Compute A = z*u/r + (1/r)*dv/d(lon) -> wka
 !    and B = z*v/r - (1/r)*du/d(lon) -> wkb:
 !where z = sin(lat) and r = cos(lat):

 !Convert v1 & om1 (= u_1/r) to semi-spectral space as wka & wkb:
wka=v1
call forfft(ng,nt,wka,trig,factors) 
wkb=om1
call forfft(ng,nt,wkb,trig,factors) 

 !Compute longitudinal derivatives of wka & wkb:
call deriv(ng,nt,rk,wka,wkc)
call deriv(ng,nt,rk,wkb,wkd)

 !Recover physical fields (inverse FFT):
call revfft(ng,nt,wkc,trig,factors) 
call revfft(ng,nt,wkd,trig,factors) 

 !Complete definition of A & B:
do i=1,nt
  wka(:,i)=slat*om1(:,i)+clati*wkc(:,i)
  wkb(:,i)=tlat*v1(:,i)-wkd(:,i)
enddo
 !tlat = tan(lat) above; *** Do not re-use wka or wkb ***

 !Get physical space velocity divergence -> d1:
d1=ds1
call revfft(ng,nt,d1,trig,factors) 
 !*** Do not re-use d1 ***

 !Get physical space derivatives of divergence:
call deriv(ng,nt,rk,ds1,wkg)
call revfft(ng,nt,wkg,trig,factors) ! wkg = d(delta)/d(lon)
call latder(d1,wkc)                 ! wkc = d(delta)/d(lat)

 !Compute the nonlinear part of the velocity divergence tendency:
usq1=u1**2+v1**2 ! *** Do not re-use usq1 ***
sds1=two*(wka*(z1-wka)-wkb*(wkb+d1))-usq1-d1**2-om1*wkg-v1*wkc
 !om1 = u_1/r on rhs above; *** wka & wkb now safe to re-use below ***

 !Add effect of fixed topography (if present) --- layer 1 only:
if (topogr) sds1=sds1-tsds

 !Convert to semi-spectral space and de-alias:
call dealias(sds1)

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Obtain delta source for layer 2 (sds2):

 !Compute A = z*u/r + (1/r)*dv/d(lon) -> wka
 !    and B = z*v/r - (1/r)*du/d(lon) -> wkb:
 !where z = sin(lat) and r = cos(lat):

 !Convert v2 & om2 (= u_2/r) to semi-spectral space as wka & wkb:
wka=v2
call forfft(ng,nt,wka,trig,factors) 
wkb=om2
call forfft(ng,nt,wkb,trig,factors) 

 !Compute longitudinal derivatives of wka & wkb:
call deriv(ng,nt,rk,wka,wkc)
call deriv(ng,nt,rk,wkb,wkd)

 !Recover physical fields (inverse FFT):
call revfft(ng,nt,wkc,trig,factors) 
call revfft(ng,nt,wkd,trig,factors) 

 !Complete definition of A & B:
do i=1,nt
  wka(:,i)=slat*om2(:,i)+clati*wkc(:,i)
  wkb(:,i)=tlat*v2(:,i)-wkd(:,i)
enddo
 !tlat = tan(lat) above; *** Do not re-use wka or wkb ***

 !Get physical space velocity divergence -> d2:
d2=ds2
call revfft(ng,nt,d2,trig,factors) 
 !*** Do not re-use d2 ***

 !Get physical space derivatives of divergence:
call deriv(ng,nt,rk,ds2,wkg)
call revfft(ng,nt,wkg,trig,factors) ! wkg = d(delta)/d(lon)
call latder(d2,wkc)                 ! wkc = d(delta)/d(lat)

 !Compute the nonlinear part of the velocity divergence tendency:
usq2=u2**2+v2**2 ! *** Do not re-use usq2 ***
sds2=two*(wka*(z2-wka)-wkb*(wkb+d2))-usq2-d2**2-om2*wkg-v2*wkc
 !om2 = u_2/r on rhs above; *** wka & wkb now safe to re-use below ***

 !Convert to semi-spectral space and de-alias:
call dealias(sds2)

!---------------------------------------------------------------
 !gamma source (these are coupled through pressure effects)

 !First obtain c^2*Lap(div(h*(u,v))) in each layer as wkg & wkh;
 !both of these terms appear in each layer's gamma source term.

!::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Compute c_1^2*div((u_1,v_1)*h_1) -> wke:
wka=h1
call forfft(ng,nt,wka,trig,factors) 
call deriv(ng,nt,rk,wka,wkd)
call revfft(ng,nt,wkd,trig,factors) ! wkd = dh_1/d(lon)
call latder(h1,wkc)                 ! wkc = dh_1/d(lat)
wke=d1*h1+om1*wkd+v1*wkc
 !Note om1 = u_1/r on rhs above

 !If thermal damping is present, add its contribution:
if (thermal) wke=wke+rth*h1

 !Compute Laplacian of wke = div(h_1*(u_1,v_1)) after de-aliasing:
call dealias(wke)
call laplace(wke,wkg)
wkg=csq1*wkg
 !wkg = c_1^2*Lap(div(h_1*(u_1,v_1))) in semi-spectral space

!::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Compute c_2^2*div((u_2,v_2)*h_2) -> wke:
wka=h2
call forfft(ng,nt,wka,trig,factors) 
call deriv(ng,nt,rk,wka,wkd)
call revfft(ng,nt,wkd,trig,factors) ! wkd = dh_2/d(lon)
call latder(h2,wkc)                 ! wkc = dh_2/d(lat)
wke=d2*h2+om2*wkd+v2*wkc
 !Note om2 = u_2/r on rhs above

 !If thermal damping is present, add its contribution:
if (thermal) wke=wke+rth*h2

 !Compute Laplacian of wke after de-aliasing:
call dealias(wke)
call laplace(wke,wkh)
wkh=csq2*wkh
 !wkh = c_2^2*Lap(div(h_2*(u_2,v_2))) in semi-spectral space

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Obtain gamma source for layer 1 (sgs1):

 !Define wkf = f*zeta_1 & wkd = 2*f*beta*v_1:
do i=1,nt
  wkf(:,i)=cof*z1(:,i)            !cof = f
  wkd(:,i)=dfb*v1(:,i)            !dfb = 2*f*beta
enddo

 !Compute div((u_1,v_1)*Z_1) where Z_1 = f*zeta_1:
wka=wkf
call forfft(ng,nt,wka,trig,factors)
call deriv(ng,nt,rk,wka,wke)
call revfft(ng,nt,wke,trig,factors) ! wke = dZ/d(lon)
call latder(wkf,wkc)                ! wkc = dZ/d(lat)

 !Store div((u_1,v_1)*Z_1) + 2*f*beta*v_1 in sgs1 temporarily:
sgs1=d1*wkf+om1*wke+v1*wkc+wkd
 !De-alias and convert to semi-spectral space:
call dealias(sgs1)

 !Define B = c_1^2*h_1 + (rho_2/rho_1)*c_2^2*h_2 + (u_1^2 + v_1^2)/2 -> wkb:
wkb=csq1*h1+denrat*csq2*h2+f12*usq1
 !De-alias and convert to semi-spectral space:
call dealias(wkb)
 !Add effect of fixed topography (if present) --- layer 1 only:
if (topogr) wkb=wkb+tsgs
 !Calculate dB/d(lon) -> wkf (keep this semi-spectral):
call deriv(ng,nt,rk,wkb,wkf)

 !Complete calculation of (de-aliased) nonlinear part of gamma tendency:
sgs1=wkg+denrat*wkh+fpole*wkf-sgs1
 !wkg & wkh are defined above as the Laplacian of c^2*div(h*(u,v))
 !in layers 1 and 2, respectively.

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::
 !Obtain gamma source for layer 2 (sgs2):

 !Define wkf = f*zeta_2 & wkd = 2*f*beta*v_2:
do i=1,nt
  wkf(:,i)=cof*z2(:,i)            !cof = f
  wkd(:,i)=dfb*v2(:,i)            !dfb = 2*f*beta
enddo

 !Compute div((u_2,v_2)*Z_2) where Z_2 = f*zeta_2:
wka=wkf
call forfft(ng,nt,wka,trig,factors)
call deriv(ng,nt,rk,wka,wke)
call revfft(ng,nt,wke,trig,factors) ! wke = dZ/d(lon)
call latder(wkf,wkc)                ! wkc = dZ/d(lat)

 !Store div((u_2,v_2)*Z_2) + 2*f*beta*v_2 in sgs2 temporarily:
sgs2=d2*wkf+om2*wke+v2*wkc+wkd
 !De-alias and convert to semi-spectral space:
call dealias(sgs2)

 !Define B = c_1^2*h_1 + c_2^2*h_2 + (u_2^2 + v_2^2)/2 -> wkb:
wkb=csq1*h1+csq2*h2+f12*usq2
 !De-alias and convert to semi-spectral space:
call dealias(wkb)
 !Calculate dB/d(lon) -> wkf (keep this semi-spectral):
call deriv(ng,nt,rk,wkb,wkf)

 !Complete calculation of (de-aliased) nonlinear part of gamma tendency:
sgs2=wkg+wkh+fpole*wkf-sgs2
 !wkg & wkh are defined above as the Laplacian of c^2*div(h*(u,v))
 !in layers 1 and 2, respectively.

!-----------------------------------------------------
 !Remove global mean values of sds & sgs:
rhs=sds1(:,1)*clat
avgval=(f1112*(rhs(1)+rhs(ng))+sum(rhs(2:ngm1)))*rsumi
sds1(:,1)=sds1(:,1)-avgval

rhs=sds2(:,1)*clat
avgval=(f1112*(rhs(1)+rhs(ng))+sum(rhs(2:ngm1)))*rsumi
sds2(:,1)=sds2(:,1)-avgval

rhs=sgs1(:,1)*clat
avgval=(f1112*(rhs(1)+rhs(ng))+sum(rhs(2:ngm1)))*rsumi
sgs1(:,1)=sgs1(:,1)-avgval

rhs=sgs2(:,1)*clat
avgval=(f1112*(rhs(1)+rhs(ng))+sum(rhs(2:ngm1)))*rsumi
sgs2(:,1)=sgs2(:,1)-avgval

return
end subroutine source

 ! End main program
end program dgbal
!=======================================================================
