module routine_mod
use global_mod
use forces_mod
implicit none

contains 

!====================================================
!           RELAX INITIAL CONFIGURATION 
!====================================================
subroutine relax_t0()
implicit none
integer :: i
logical :: flag2
real*8 :: kBT(3), temp0, dtR
real*8 :: fmax

temp0 = 0.0d0

write(*,*)'----------------------------------------'
write(*,*)'           THE SYSTEM IS RELAXING       '
write(*,*)'----------------------------------------'

flag2 = .true.
do while(flag2)
    flag2 = .false.
    ft = 0.0d0
    fs = 0.0d0
    fb = 0.0d0
    fc = 0.0d0
    energy=0.0d0 

    ! calculate the elastic forces in the rods
    call compute_rods_forces()
    call compute_contact_forces()

    ft = fs + fb + fc 
    
    if(energy .gt. kc .and. kc .gt. 0.0d0)then
        flag2 = .true.
    end if

    dtR = dt
    fmax = maxval(abs(ft(:,:)))
    do while (dtR .gt. 0.01d0/fmax)
        dtR = dtR*0.5d0
    end do
    write(*,*)dtR

    do i=1,np
        call RANDOM_NUMBER(kBT)
        kBT(1) = (kBT(1)-0.5d0)
        kBT(2) = (kBT(2)-0.5d0)
        kBT(3) = (kBT(3)-0.5d0)
        dx = ft(i,1:3)*dtR !+ temp0*kBT(:)*dtR
        x(i,1:3) = x(i,1:3) + dx
        x_rod(i,1:3) = x_rod(i,1:3) + dx
    end do
    
    !Rearanging the beads according to periodic boundary conditions
    call periodicity_t0()
    write(*,*)'energy = ', energy
end do
end subroutine relax_t0

!===========================================================
!        GET RODS' POSITION BAASED ON THE CENTERED BEADS
!===========================================================
subroutine rod_position() 
    implicit none
    integer :: n, b0, bf, bc
    
    do n=1,nrods
        b0 = def_rods(n,1);  bf = def_rods(n,2);
        bc = nint((b0+bf)*0.5d0)
        rodx(n,1:3) = x(bc,1:3)
    end do
end subroutine rod_position

!=============================================================================
!                               REDO X_ROD
! Reinitiate the x_rod after the beads have been rearranged according
! to periodic boundary conditions
! ============================================================================
subroutine x_rod_correct()
    implicit none
    integer :: n, i
    real*8 :: r(3), rmod, xa(3), xb(3)
    do n=1, nrods
        x_rod(def_rods(n,1),:) = x(def_rods(n,1),:) !first bead of the rod is located at the real position of the bead
        do i=def_rods(n,1)+1, def_rods(n,2) 
            xa = x(i,:)
            xb = x(i-1,:)
            call calc_r_p(xa, xb, r, rmod)   
            x_rod(i,:) = x_rod(i-1,:) + r
        end do
   end do
end subroutine x_rod_correct

!=============================================================================
!                APPLY PERIODIC BOUNDARY CONDITIONS AT t=0
!============================================================================
subroutine periodicity_t0()
    implicit none
    integer :: i
    
    do i=1,np        
        if(x(i,1) .gt. Lx*0.5d0)then ; x(i,1) = x(i,1)-Lx ; end if
        if(x(i,1) .lt. -Lx*0.5d0)then ; x(i,1) = x(i,1)+Lx ; end if
    
        if(x(i,2) .gt. Ly*0.5d0)then ; x(i,2) = x(i,2)-Ly ; end if
        if(x(i,2) .lt. -Ly*0.5d0)then ; x(i,2) = x(i,2)+Ly ; end if
    
        if(x(i,3) .gt. Ly*0.5d0)then ; x(i,3) = x(i,3)-Lz ; end if
        if(x(i,3) .lt. -Lz*0.5d0)then ; x(i,3) = x(i,3)+Lz ; end if
    end do
end subroutine periodicity_t0

!=============================================================================
!    CALCULATE THE BEADS' VELOCITY BASED ON THE FORCES AND MOBILITY MATRIX
!=============================================================================
subroutine compute_vel()
    implicit none
    integer :: i,j,p
    real*8 :: ft2(1:np,1:3)
    
    ft2 = fs + fb
    ft = fb + fs + fc + fg
    ! note: HI distrubances from other beads only account for elastic forces in the rod
    u = 0.0d0 ! reinitiate velocity to zero before computing it based on the forces and mobility matrix
        do i=1,np
            ! Stokes' law. This is related to the terms in the main diagonal
            u(i,1) = u(i,1) + Mob(i,i,1,1)*ft(i,1) + Mob(i,i,1,2)*ft(i,2) + Mob(i,i,1,3)*ft(i,3)
            u(i,2) = u(i,2) + Mob(i,i,2,1)*ft(i,1) + Mob(i,i,2,2)*ft(i,2) + Mob(i,i,2,3)*ft(i,3)
            u(i,3) = u(i,3) + Mob(i,i,3,1)*ft(i,1) + Mob(i,i,3,2)*ft(i,2) + Mob(i,i,3,3)*ft(i,3)
            ! Hydrodynamic interactions between the different beads
            if(hydrodynamic)then
                p=1
                do while(Hngb(i,p) .ne. 0)
                    j=Hngb(i,p)
                    if(j .ne. i)then
                        u(i,1) = u(i,1) + Mob(i,j,1,1)*ft2(j,1) + Mob(i,j,1,2)*ft2(j,2) + Mob(i,j,1,3)*ft2(j,3)
                        u(i,2) = u(i,2) + Mob(i,j,2,1)*ft2(j,1) + Mob(i,j,2,2)*ft2(j,2) + Mob(i,j,2,3)*ft2(j,3)
                        u(i,3) = u(i,3) + Mob(i,j,3,1)*ft2(j,1) + Mob(i,j,3,2)*ft2(j,2) + Mob(i,j,3,3)*ft2(j,3) 
                    end if
                    p=p+1
                end do ! inner loop for beads
            end if
        end do
end subroutine compute_vel

!=============================================================================
!       EVOLVE THE POSITION OF THE BEADS BASED ON THE VELOCITY, 
!       BROWNIAN MOTION, AND POSSIBLE JEFFERY ORBIT CORRECTIONS
!=============================================================================
subroutine evolve_x()
    implicit none
    integer :: i !index for beads
    real*8 :: r_eff, beta_eff ! effective aspect ratio and beta for Jefery's orbit
    real*8 :: pl(3), xcm(3), Epl(3), plEpl, plEplpl(3) 
    integer :: Irod ! index of the rod to which the bead belongs
    integer :: count_n ! number of beads in the rod to which the bead belongs
    integer :: ni ! index for the beads in the rod to which the bead belongs
    
    ! guaranting that the time step is small enough to avoid jumps larger than the permited
    noise = noise/dsqrt(dt) 
    dt = t_adp
    u_ref = maxval(abs(u(:,:))) ! bead's largets velocity 
    do while (dt .gt. 1d-1/u_ref) !ensuring maximum displacement
        dt = dt*0.5d0 ! to gurantee i'm always printing at specific interval
        write(*,*)dt
    end do    
    noise = noise*dsqrt(dt)
    ! physical parameters for Jeffery's orbit correction
    r_eff = bprod*dsqrt(8.0d0*pi/(16.35d0*log(bprod*1.0d0)))
    beta_eff = (r_eff**2 - 1.0d0)/(r_eff**2 + 1.0d0)
    ! evolving the beads position
    do i=1,np
        dx = ( u(i,:)*dt + noise(i,:) )
        x(i,:) = x(i,:) + dx
        x_rod(i,:) = x_rod(i,:) + dx
        ! imposing flow to the beads
        !introcing flow induced dynamics
        if(shear)then
            x(i,1) = x(i,1) + gamma*(x(i,3))*dt
            x_rod(i,1) = x_rod(i,1) + gamma*(x_rod(i,3))*dt
            !Jefery's correction
            if(jeffery)then
                Irod = connect(i,1)
                xcm(:) = 0.0d0
                count_n = 0
                do ni=def_rods(Irod,1), def_rods(Irod,2)
                    xcm(:) = xcm(:) + x_rod(ni,:)
                    count_n = count_n + 1
                end do
                xcm(:) = xcm(:)/count_n
                pl(:) = x_rod(i,:) - xcm(:)
                Epl(1) = pl(3)*0.5d0*gamma
                Epl(2) = 0.0d0*gamma
                Epl(3) = pl(1)*0.5d0*gamma 
                plEpl = pl(3)*pl(1)*gamma
                plEplpl(:) = plEpl*pl(:)

                x(i,:) = x(i,:) + (beta_eff-1.0d0)*(Epl - plEplpl)*dt
                x_rod(i,:) = x_rod(i,:) + (beta_eff-1.0d0)*(Epl - plEplpl)*dt
            end if
        end if
    end do

end subroutine evolve_x

end module routine_mod
