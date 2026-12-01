! Material-point driver for history-dependent UMATs: calls UMAT the way
! Abaqus/Standard does for one integration point over a sequence of increments.
! stdin:
!   line 1:  NPROPS, PROPS(1..NPROPS)
!   line 2:  NSTATV
!   then one line per call:  MODE  DTIME  F(9, row by row)
!     MODE 1: an accepted increment (state variables carried forward)
!     MODE 0: a trial call from the current state (state left unchanged),
!             used for finite-difference tangents
! stdout per call: STRESS(6), then DDSDDE(6,6) row by row.
program driver_visco
  implicit none
  real(8) :: stress(6), ddsdde(6,6), sse, spd, scd, rpl, ddsddt(6), &
       drplde(6), drpldt, stran(6), dstran(6), time(2), dtime, temp, dtemp, &
       predef(1), dpred(1), coords(3), drot(3,3), pnewdt, celent, &
       dfgrd0(3,3), dfgrd1(3,3), f(9), props(100), line(102)
  real(8), allocatable :: statev(:), trial(:)
  integer :: jstep(4), ios, i, nprops, nstatv, mode, kinc
  character(len=80) :: cmname = 'VISCO'
  read(*,*) nprops, props(1:nprops)
  read(*,*) nstatv
  allocate(statev(nstatv), trial(nstatv))
  statev = 0d0
  time = 0d0
  kinc = 0
  dfgrd0 = 0d0; do i = 1, 3; dfgrd0(i,i) = 1d0; end do
  do
    read(*,*,iostat=ios) line(1:11)
    if (ios /= 0) exit
    mode = nint(line(1))
    dtime = line(2)
    f = line(3:11)
    dfgrd1 = transpose(reshape(f, [3,3]))
    trial = statev
    stress = 0d0; ddsdde = 0d0; pnewdt = 1d0
    call umat(stress, trial, ddsdde, sse, spd, scd, rpl, ddsddt, drplde, drpldt, &
         stran, dstran, time, dtime, temp, dtemp, predef, dpred, cmname, 3, 3, 6, &
         nstatv, props, nprops, coords, drot, pnewdt, celent, dfgrd0, dfgrd1, 1, 1, &
         1, 1, jstep, kinc)
    if (mode == 1) then
      statev = trial
      dfgrd0 = dfgrd1
      time = time + dtime
      kinc = kinc + 1
    end if
    write(*,'(6es24.16)') stress
    do i = 1, 6
      write(*,'(6es24.16)') ddsdde(i,:)
    end do
  end do
end program driver_visco
