module forces_mod
use global_mod
use periodic_mod
implicit none

contains 

! ==================================================================
!           SUBROUTINES TO COMPUTE ROD ELASTIC FORCES
! ==================================================================
subroutine compute_rods_forces()
implicit none
integer :: n, na, nb, nc, i ! auxiliary integers for loops
real*8 :: w(3), wmod, v(3), vmod, v_dot_w ! auxiliary variables for local segment vectors and their moduli
real*8 :: ksd2, kbd2 ! auxiliary variables for the stretching and bending energy calculations

ksd2 = ks*0.5d0 ! auxiliary variable for the stretching energy calculation
kbd2 = kb*0.5d0 ! auxiliary variable for the bending energy calculation

fs = 0.0d0 ! reinitiate stretching forces to zero
fb = 0.0d0 ! reinitiate bending forces to zero

do n=1,nrods ! loop over rods
    ! + get the indices of the first and second beads of the rod
    nb = def_rods(n,1)
    nc = def_rods(n,1)+1
    ! + check that the indices are correct, to avoid out of bounds errors
    if(nc .gt. np .or. nc .lt. 1)then
        write(*,*)'check nc = ', nc
        write(*,*)'rod #', n
        pause
    end if  
    if(nb .gt. np .or. nb .lt. 1)then
        write(*,*)'check nb = ', nb
        write(*,*)'rod #', n
        pause
    end if  
    ! + get the vector between the first and second beads of the rod, and its modulus
    w = x_rod(nc,1:3) - x_rod(nb,1:3)
    wmod = dsqrt(w(1)**2 + w(2)**2 + w(3)**2)
    ! + compute the stretching forces between the first and second beads of the rod, and the stretching energy of the segment
    fs(nb,1:3) = fs(nb,1:3) + ks*(wmod-2.0d0)*w/wmod
    fs(nc,1:3) = fs(nc,1:3) - ks*(wmod-2.0d0)*w/wmod
    energy = energy + ksd2*(wmod-2.0d0)**2
    ! + loop over the beads in the rod excluding the ends
    do i=def_rods(n,1)+1,def_rods(n,2)-1
        ! na-----nb----nc 
        ! v=xb-xa ## w=xc-xb
        na = nb ! update the index of the first bead of the three beads segment
        nb = nc ! update the index of the second bead of the three beads segment
        nc = nc+1 ! update the index of the third bead of the three beads segment 
        v = w ! update first segment between of the three beads segment based on the previous one
        vmod = wmod ! update the modulus of the first segment between of the three beads segment based on the previous one
        w = x_rod(nc,1:3) - x_rod(nb,1:3) ! compute the second segment between of the three beads segment
        wmod = dsqrt(w(1)**2 + w(2)**2 + w(3)**2) ! compute the modulus of the second segment between of the three beads segment
        v_dot_w = v(1)*w(1) + v(2)*w(2) + v(3)*w(3) ! compute the dot product between the two segments of the three beads segment
        ! + compute the stretching forces between the second and third beads of the rod, and the stretching energy of the segment
        ! note: the strethcing force between the first and second beads has been previously computed in the last iteration of the loop
        fs(nb,1:3) = fs(nb,1:3) + ks*(wmod-2.0d0)*w/wmod
        fs(nc,1:3) = fs(nc,1:3) - ks*(wmod-2.0d0)*w/wmod
        energy = energy + ksd2*(wmod-2.0d0)**2
        ! + compute the bending forces between the three beads of the rod, and the bending energy of the segment
        ! force on the first bead (na)
        fb(na,:) = fb(na,:) - ( w(:)/(vmod*wmod) - v(:)*v_dot_w/(wmod*vmod**3) )*kbd2
        ! force on the second bead (nb)
        fb(nb,:) = fb(nb,:) + ( w(:)/(vmod*wmod) - v(:)*v_dot_w/(wmod*vmod**3) )*kbd2
        fb(nb,:) = fb(nb,:) - ( v(:)/(vmod*wmod) - w(:)*v_dot_w/(vmod*wmod**3) )*kbd2
        ! force on the third bead (nc)
        fb(nc,:) = fb(nc,:) + ( v(:)/(vmod*wmod) - w(:)*v_dot_w/(vmod*wmod**3) )*kbd2  
        ! bending energy
        energy = energy + kbd2*(1.0d0 - v_dot_w/(vmod*wmod))
    end do
end do ! out loop for rods
end subroutine compute_rods_forces

!================================================================
! SUBROUTINES TO COMPUTE ROD CONTACT FORCES
!================================================================
subroutine compute_contact_forces()
implicit none
integer :: i, j, p ! auxiliary integers for loops
real*8 :: r(3), rmod, xa(3), xb(3) ! auxiliary variables for the vector between two beads and its modulus, and the position of the two beads
real*8 :: kcd2 ! auxiliary variable for the contact energy calculation
integer :: i_ngbs(2) ! auxiliary variable to store the indices of the two neighboring beads in the rod, to avoid computing contact forces between them

kcd2 = kc*0.5d0 ! auxiliary variable for the contact energy calculation

fc = 0.0d0 ! reinitiate contact forces to zero

do i=1,np ! loop over beads
    i_ngbs(1) = connect(i,2) ! get the index of the first neighboring bead in the rod
    i_ngbs(2) = connect(i,3) ! get the index of the second neighboring bead in the rod
    p=1 ! auxiliary variable to loop over the neighbors of the bead i
    do while(ngb(i,p) .ne. 0) ! loop over the neighbors of the bead i based on the neighbor list for contact forces
        j=ngb(i,p) ! get the index of the neighboring bead j
        if(j .ne. i .and. j .ne. i_ngbs(1) .and. j .ne. i_ngbs(2))then ! check that the neighboring bead j is not the same as bead i, or a rod neighboring bead, to avoid computing contact forces between them
            xa = x(i,:) ! get the position of bead i
            xb = x(j,:) ! get the position of bead j
            call calc_r_p(xa, xb, r, rmod) ! compute the distance vector between bead i and the closest image of bead j considering periodic boundary conditions    
            if(rmod .le. 2.0d0)then ! check if the distance between the two beads is smaller than the contact distance (2.0d0, which is the diameter of the beads), to compute contact forces
                fc(i,1:3) = fc(i,1:3) + (2.0d0-rmod)*kc*r/rmod ! compute the contact force between bead i and bead j, and add it to the total contact force of bead i
                energy = energy + kcd2*(2.0d0-rmod)**2 ! compute the contact energy between bead i and bead j, and add it to the total energy of the system
            end if
        end if
        p=p+1 ! update the auxiliary variable to loop over the neighbors of the bead i
    end do ! inner loop for beads    
end do ! out loop for beads
end subroutine compute_contact_forces

end module forces_mod