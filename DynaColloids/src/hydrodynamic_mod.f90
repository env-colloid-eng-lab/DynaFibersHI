module hydrodynamic_mod
use global_mod
use periodic_mod
implicit none

contains 

! ========================================================
!          SUBROUTINE TO COMPUTE MOBILITY MATRIX
! ========================================================
subroutine mobility_matrix()
    implicit none
    integer*8 :: i, j ! auxiliary integers for loops
    integer*8 :: ci, cj ! auxiliary integers for loops over the components of the mobility matrix
    real*8 :: r(3), rr(3,3), xa(3), xb(3) ! auxiliary variables for the distance vector between two beads, its diadic product, and the position of the two beads
    real*8 :: rmod, rmod2 ! auxiliary variables for the modulus of the distance vector between two beads, and its square
    real*8 :: rId6pi(3,3), r2Id3(3,3), r9Id32(3,3) ! auxiliary variables for the mobility matrix calculation, to avoid computing the same value multiple times
    real*8 :: r8pi, r6pi, r3d32 ! auxiliary variables for the mobility matrix calculation, to avoid computing the same value multiple times
     
    ! precompute the values for the mobility matrix calculation to avoid computing the same value multiple times in the loops
    rId6pi = idt/(6.0d0*pi) 
    r2Id3 = 2.0d0*idt/3.0d0 
    r9Id32 = 9.0d0*idt/32.0d0 
    r8pi = 8.0d0*pi
    r6pi = 6.0d0*pi
    r3d32 = 3.0d0/32.0d0
    ! reinitiate the mobility matrix to zero before computing it
    Mob = 0.0d0
    ! + compute the mobility matrix based on the Rotne-Prager-Yamakawa tensor for each pair of beads in the system, including the self-mobility
    do i=1,np ! loop over beads
        do j=1,np ! loop over beads
            if (.not. interrod_hi) then
                if (connect(i,1) /= connect(j,1)) cycle
            end if
            if(i .eq. j)then ! if the two beads are the same, we compute the self-mobility based on Stokes' law
                Mob(i,j,1:3,1:3) = rId6pi ! self-mobility based on Stokes' law
            else
                xa = x(i,:) ! get the position of bead i
                xb = x(j,:) ! get the position of bead j
                call calc_r_p(xa, xb, r, rmod) ! compute the distance vector between bead i and the closest image of bead j considering periodic boundary conditions, and its modulus
                rmod2 = rmod**2  ! compute the square of the modulus of the distance vector between bead i and bead j, to avoid computing it multiple times in the following calculations
                !   compute the diadic product of the distance vector between bead i and bead j
                do ci=1,3
                    do cj=1,3
                        rr(ci,cj) = r(ci)*r(cj)/(rmod2)
                    end do
                end do
                !  compute the mobility matrix between bead i and bead j based on the Rotne-Prager-Yamakawa tensor
                if (rmod .gt. 2.0d0) then
                    Mob(i,j,:,:) = ( (1.0d0 + 2.0d0/(3.0d0*rmod**2))*idt + (1.0d0 - 2.0d0/(rmod**2))*rr )/(8.0d0*pi*rmod)
                else
                    Mob(i,j,:,:) = ( (1.0d0 - 9.0d0*rmod/(32.0d0))*idt + (3.0d0*rmod/32.0d0)*rr )/(6.0d0*pi)
                end if
                ! if (rmod .gt. 2.0d0) then
                !     ! Mob(i,j,:,:) = ( (idt + r2Id3/(rmod2)) + (1.0d0 - 2.0d0/(rmod2))*rr )/(r8pi*rmod)
                ! else
                !     Mob(i,j,:,:) = ( (idt - r9Id32*rmod) + (r3d32*rmod)*rr )/(r6pi)
                ! end if
            end if
        end do ! inner loop for beads    
    end do ! out loop for beads 
end subroutine mobility_matrix

! ==================================================================
!    SUBROUTINE TO COMPUTE MOBILITY MATRIX USING NEIGHBORING LIST
! ==================================================================
subroutine mobility_matrix_ngb()
    implicit none
    integer*8 :: i, j, p ! auxiliary integers for loops
    integer*8 :: ci, cj ! auxiliary integers for loops over the components of the mobility matrix
    real*8 :: r(3), rr(3,3), xa(3), xb(3) ! auxiliary variables for the distance vector between two beads, its diadic product, and the position of the two beads
    real*8 :: rmod, rmod2 ! auxiliary variables for the modulus of the distance vector between two beads, and its square
    real*8 :: rId6pi(3,3), r2Id3(3,3), r9Id32(3,3) ! auxiliary variables for the mobility matrix calculation, to avoid computing the same value multiple times
    real*8 :: r8pi, r6pi, r3d32 ! auxiliary variables for the mobility matrix calculation, to avoid computing the same value multiple times

    ! precompute the values for the mobility matrix calculation to avoid computing the same value multiple times in the loops
    rId6pi = idt/(6.0d0*pi)  ! 
    r2Id3 = 2.0d0*idt/3.0d0
    r9Id32 = 9.0d0*idt/32.0d0
    r8pi = 8.0d0*pi
    r6pi = 6.0d0*pi
    r3d32 = 3.0d0/32.0d0
    ! reinitiate the mobility matrix to zero before computing it
    Mob = 0.0d0
    ! + compute the mobility matrix based on the Rotne-Prager-Yamakawa tensor for each pair of beads in the system, including the self-mobility, using the neighboring list for hydrodynamic interactions to avoid computing the mobility matrix between beads that are far away and do not have significant hydrodynamic interactions
    do i=1,np ! loop over beads
        Mob(i,i,1:3,1:3) = rId6pi !self-mobility
        p=1 ! auxiliary variable to loop over the neighbors of the bead i
        do while(Hngb(i,p) .ne. 0) ! loop over the neighbors of the bead i based on the neighbor list for hydrodynamic interactions
            j=Hngb(i,p) ! get the index of the neighboring bead j
            if(j .ne. i)then ! check that the neighboring bead j is not the same as bead i, to avoid computing the self-mobility multiple times
                xa = x(i,:) ! get the position of bead i
                xb = x(j,:) ! get the position of bead j
                call calc_r_p(xa, xb, r, rmod) ! compute the distance vector between bead i and the closest image of bead j considering periodic boundary conditions, and its modulus
                rmod2 = rmod**2 ! compute the square of the modulus of the distance vector between bead i and bead j, to avoid computing it multiple times in the following calculations
                !   compute the diadic product of the distance vector between bead i and bead j
                do ci=1,3
                    do cj=1,3
                        rr(ci,cj) = r(ci)*r(cj)/(rmod2)
                    end do
                end do
                !  compute the mobility matrix between bead i and bead j based on the Rotne-Prager-Yamakawa tensor
                if (rmod .gt. 2.0d0) then
                    Mob(i,j,:,:) = ( (1.0d0 + 2.0d0/(3.0d0*rmod**2))*idt + (1.0d0 - 2.0d0/(rmod**2))*rr )/(8.0d0*pi*rmod)
                else
                    Mob(i,j,:,:) = ( (1.0d0 - 9.0d0*rmod/(32.0d0))*idt + (3.0d0*rmod/32.0d0)*rr)/(6.0d0*pi)
                end if
                ! if (rmod .gt. 2.0d0) then
                !     ! Mob(i,j,:,:) = ( (idt + r2Id3/(rmod2)) + (1.0d0 - 2.0d0/(rmod2))*rr )/(r8pi*rmod)
                ! else
                !     Mob(i,j,:,:) = ( (idt - r9Id32*rmod) + (r3d32*rmod)*rr )/(r6pi)
                ! end if
            end if
            p=p+1 ! update the auxiliary variable to loop over the neighbors of the bead i
        end do ! inner loop for beads    
    end do ! out loop for beads 
end subroutine mobility_matrix_ngb

! =================================================================================
!           BROWNIAN DYNAMICS WITH HTDRODYNAMIC INTERACTIOS USING TEA
! TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668
! The current method just work if the particles do not HI with their own images,
! otherwise, we'll lose the benefit of the neighboring list
! =================================================================================
subroutine BD_TEA_v2_ngb(it)
    implicit none
    integer,intent(in) :: it ! current iteration of the simulation, to update the Brownian motion with HI using TEA only every Hnbg_updt iterations to save computational time, since the mobility matrix does not change much between iterations
    real*8 :: w(1:np,1:3) ! auxiliary variable for the gaussian random vector used to compute the Brownian motion with HI
    integer :: i, j, p ! auxiliary integers for loops
    real*8 :: beta ! auxiliary variable for the method 
    real*8 :: eps  ! auxiliary variable for the method
    real*8 :: aux  ! auxiliary variable
    integer :: N   ! total number of degrees of freedom in the system (number of beads * 3)
    real*8 :: zeta ! auxiliary variable for the method, which is the average of the diagonal elements of the mobility matrix, see eq. 19 and 20

    w = rand_gauss ! get a gaussian random vector to compute the Brownian motion with HI using TEA
    
    if(it .eq. 1 .or. mod(it,Hnbg_updt) .eq. 0)then ! update the Brownian motion with HI using TEA only every Hnbg_updt iterations to save computational time, since the mobility matrix does not change much between iterations
    ! if(it .eq. 1 .or. mod(it,20000) .eq. 0)then    
        zeta = Mob(1,1,1,1) ! get the average of the diagonal elements of the mobility matrix, which is the same for all beads since they are identical, to compute eps and beta for the method
        N = np*3 ! compute the total number of degrees of freedom in the system (number of beads * 3) to compute eps and beta for the method
        ! + Computing eps ---> eps = <Dij/Dii> for j .ne. i, see eqs. 19 and 20
        eps = 0.0d0
        do i=1,np
            p=1
            do while(Hngb(i,p) .ne. 0)
                    j=Hngb(i,p)
                if(i .ne. j)then
                    eps = eps + sum(Mob(i,j,:,:))
                end if
                p=p+1
            end do
        end do
        eps = eps/(((N)**2 - (N))*zeta)
        ! Computing beta
        beta = 1.0d0 ! beta is by construction always 1
        aux = (N-1.0d0)*eps**2 - (N-2.0d0)*eps
        beta_TEA = (1.0d0 - sqrt(1.0d0 - aux))/aux ! beta' (or beta_TEA) is comptued using eq. 26
        ! Computing C vector, see eq. 19
        C_TEA = 0.0d0
        do i=1,np
            p=1
            do while(Hngb(i,p) .ne. 0)
                j=Hngb(i,p) 
                if(j .ne. i)then
                    C_TEA(i,1) = C_TEA(i,1) + Mob(i,j,1,1)**2 + Mob(i,j,1,2)**2 + Mob(i,j,1,3)**2
                    C_TEA(i,2) = C_TEA(i,2) + Mob(i,j,2,1)**2 + Mob(i,j,2,2)**2 + Mob(i,j,2,3)**2
                    C_TEA(i,3) = C_TEA(i,3) + Mob(i,j,3,1)**2 + Mob(i,j,3,2)**2 + Mob(i,j,3,3)**2
                end if
                p=p+1 
            end do
            C_TEA(i,1) = 1.0d0 / sqrt(1.0d0 + beta_TEA**2*C_TEA(i,1)/zeta**2)
            C_TEA(i,2) = 1.0d0 / sqrt(1.0d0 + beta_TEA**2*C_TEA(i,2)/zeta**2)
            C_TEA(i,3) = 1.0d0 / sqrt(1.0d0 + beta_TEA**2*C_TEA(i,3)/zeta**2)
        end do
    end if
    noise = 0.0d0
    do i=1,np
        noise(i,1) = noise(i,1) + Mob(i,i,1,1)*w(i,1) + Mob(i,i,1,2)*w(i,2) + Mob(i,i,1,3)*w(i,3)
        noise(i,2) = noise(i,2) + Mob(i,i,2,1)*w(i,1) + Mob(i,i,2,2)*w(i,2) + Mob(i,i,2,3)*w(i,3)
        noise(i,3) = noise(i,3) + Mob(i,i,3,1)*w(i,1) + Mob(i,i,3,2)*w(i,2) + Mob(i,i,3,3)*w(i,3)
        ! Hydrodynamic interactions between the different beads
        p=1
        do while(Hngb(i,p) .ne. 0)
            j=Hngb(i,p)
            if(j .ne. i)then                
                ! Brownian forces correction according to TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668
                noise(i,1) = noise(i,1) + beta_TEA*(Mob(i,j,1,1)*w(j,1) + Mob(i,j,1,2)*w(j,2) + Mob(i,j,1,3)*w(j,3))
                noise(i,2) = noise(i,2) + beta_TEA*(Mob(i,j,2,1)*w(j,1) + Mob(i,j,2,2)*w(j,2) + Mob(i,j,2,3)*w(j,3))
                noise(i,3) = noise(i,3) + beta_TEA*(Mob(i,j,3,1)*w(j,1) + Mob(i,j,3,2)*w(j,2) + Mob(i,j,3,3)*w(j,3))
            end if
            p=p+1 
        end do ! inner loop for beads
        ! Brownian forces correction according to TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668
        noise(i,1) = noise(i,1)*C_TEA(i,1)*dsqrt(2.0d0*temp*dt/Mob(i,i,1,1))
        noise(i,2) = noise(i,2)*C_TEA(i,2)*dsqrt(2.0d0*temp*dt/Mob(i,i,2,2))
        noise(i,3) = noise(i,3)*C_TEA(i,3)*dsqrt(2.0d0*temp*dt/Mob(i,i,3,3))
    end do
end subroutine BD_TEA_v2_ngb

end module hydrodynamic_mod