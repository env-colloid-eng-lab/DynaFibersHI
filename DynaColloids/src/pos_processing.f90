module pos_processing
use global_mod
use periodic_mod
use math_mod
implicit none

contains 

!==============================================================
!                PRINTING BEADS CONFIGURATION
!==============================================================
subroutine print_config()
implicit none
integer i, n
real*8 :: r(3), cm(3), rmod, p(3)

if(t_plt_freq .ge. plt_freq*t_adp .or. counter .eq. 1)then
    write(11,"(i7)")np
    write(11,"(A,es12.3)")"time = ", t
    if(nrods .ne. 1)then 
        do i=1,np
            r(:) = x(i,:)
            if (r(1) .gt. Lx*0.5d0)then
                r(1) = r(1) - Lx
            else if (r(1) .lt. -Lx*0.5d0)then
                r(1) = r(1) + Lx
            end if
            write(11,"(i4,3f11.5)")connect(i,1), r(:) 
        end do
    else
        cm(1) = sum(x_rod(:,1))/bprod
        cm(2) = sum(x_rod(:,2))/bprod
        cm(3) = sum(x_rod(:,3))/bprod
        do i=1,np
            r(:) = x_rod(i,:)-cm
            write(11,"(i4,3f11.5)")connect(i,1), r(:) 
        end do
    end if
    ! writting the rods center of masses and orientatons
    write(13,"(i7)")nrods
    write(13,"(A,es12.3)")"time = ", t
    do n=1,nrods
        r(:) = x_rod(def_rods(n,2),:) - x_rod(def_rods(n,1),:)
        rmod = dsqrt(r(1)**2 + r(2)**2 + r(3)**2)
        p(:) = r/rmod
        cm(:) = (x_rod(def_rods(n,2),:) + x_rod(def_rods(n,1),:))*0.5d0
                        
        write(13,"(i4,6f12.5)")n, cm(:), p(:)  
    end do
    t_plt_freq = 0.0d0
end if
end subroutine print_config

! =========================================================
!                     COMPUTE PP TENSOR
! =========================================================
subroutine comp_pp()
    implicit none
    integer :: n
    real*8 :: r(3), rmod, p_rod(nrods,1:3)

    pp_tensor = 0.0d0
    do n=1,nrods
        r = x_rod(def_rods(n,2),:) - x_rod(def_rods(n,1),:)
        rmod = dsqrt(r(1)**2 + r(2)**2 + r(3)**2)
        p_rod(n,:) = r/rmod
                        
        pp_tensor(1,1) = pp_tensor(1,1) + p_rod(n,1)*p_rod(n,1)
        pp_tensor(1,2) = pp_tensor(1,2) + p_rod(n,1)*p_rod(n,2)
        pp_tensor(1,3) = pp_tensor(1,3) + p_rod(n,1)*p_rod(n,3)

        pp_tensor(2,1) = pp_tensor(2,1) + p_rod(n,2)*p_rod(n,1)
        pp_tensor(2,2) = pp_tensor(2,2) + p_rod(n,2)*p_rod(n,2)
        pp_tensor(2,3) = pp_tensor(2,3) + p_rod(n,2)*p_rod(n,3)
                        
        pp_tensor(3,1) = pp_tensor(3,1) + p_rod(n,3)*p_rod(n,1)
        pp_tensor(3,2) = pp_tensor(3,2) + p_rod(n,3)*p_rod(n,2)
        pp_tensor(3,3) = pp_tensor(3,3) + p_rod(n,3)*p_rod(n,3)      
    end do
    pp_tensor = pp_tensor/nrods
end subroutine comp_pp

! =========================================================
!                     COMPUTE STRESS
! =========================================================
subroutine comp_stress()
    implicit none
    integer :: i, j, p
    real*8 :: r(3), f_brownian(np,1:3), f_cont(1:3)
    real*8 :: xa(3), xb(3), dx(3), dxmod
    integer :: i_ngbs(2), bead_0, bead_f, i_rod
    real*8 :: cm(3)

    ! caldulate the Brownian force based on the Brownian motion
    ! call bcg(np,Mob, noise/dsqrt(d/t), f_brownian)
    !call bgc_hi_ngb(Mob, noise/dsqrt(dt), f_brownian)
    ! f_brownian = noise/(dsqrt(dt)*Mob(1,1,1,1))

    ! initialize the stress tensors
    Sigma = 0.0d0
    Sigma_b = 0.0d0
    ! calculate the stress based on the contact forces and positions of the beads
    do i=1,np ! loop over beads
        p=1
        i_ngbs(1) = connect(i,2)
        i_ngbs(2) = connect(i,3)
        do while(ngb(i,p) .ne. 0)
            j=ngb(i,p)
            if(j .ne. i .and. j .ne. i_ngbs(1) .and. j .ne. i_ngbs(2))then
                xa = x(i,:)
                xb = x(j,:)
                call calc_r_p(xa, xb, dx, dxmod)
                if(dxmod .lt. 2.0d0)then 
                    f_cont(:) = kc*(2.0d0-dxmod)*dx/dxmod

                    Sigma(1,1) = Sigma(1,1) - (dx(1)*0.5d0*f_cont(1))
                    Sigma(1,2) = Sigma(1,2) - (dx(1)*0.5d0*f_cont(2))
                    Sigma(1,3) = Sigma(1,3) - (dx(1)*0.5d0*f_cont(3))

                    Sigma(2,1) = Sigma(2,1) - (dx(2)*0.5d0*f_cont(1))
                    Sigma(2,2) = Sigma(2,2) - (dx(2)*0.5d0*f_cont(2))
                    Sigma(2,3) = Sigma(2,3) - (dx(2)*0.5d0*f_cont(3))

                    Sigma(3,1) = Sigma(3,1) - (dx(3)*0.5d0*f_cont(1))
                    Sigma(3,2) = Sigma(3,2) - (dx(3)*0.5d0*f_cont(2))
                    Sigma(3,3) = Sigma(3,3) - (dx(3)*0.5d0*f_cont(3))
                    
                    !This accounts for stress due contatct forces
                    Sigma_b(1,1) = Sigma_b(1,1) - (dx(1)*0.5d0*f_cont(1))
                    Sigma_b(1,2) = Sigma_b(1,2) - (dx(1)*0.5d0*f_cont(2))
                    Sigma_b(1,3) = Sigma_b(1,3) - (dx(1)*0.5d0*f_cont(3))

                    Sigma_b(2,1) = Sigma_b(2,1) - (dx(2)*0.5d0*f_cont(1))
                    Sigma_b(2,2) = Sigma_b(2,2) - (dx(2)*0.5d0*f_cont(2))
                    Sigma_b(2,3) = Sigma_b(2,3) - (dx(2)*0.5d0*f_cont(3))

                    Sigma_b(3,1) = Sigma_b(3,1) - (dx(3)*0.5d0*f_cont(1))
                    Sigma_b(3,2) = Sigma_b(3,2) - (dx(3)*0.5d0*f_cont(2))
                    Sigma_b(3,3) = Sigma_b(3,3) - (dx(3)*0.5d0*f_cont(3))
                end if
            end if
            p=p+1
        end do ! inner loop for beads    
        ! This accounts for stress due to elastic forces in the rods
        Sigma(1,1) = Sigma(1,1) - (x_rod(i,1)*(fs(i,1)+fb(i,1))) 
        Sigma(1,2) = Sigma(1,2) - (x_rod(i,1)*(fs(i,2)+fb(i,2))) 
        Sigma(1,3) = Sigma(1,3) - (x_rod(i,1)*(fs(i,3)+fb(i,3))) 

        Sigma(2,1) = Sigma(2,1) - (x_rod(i,2)*(fs(i,1)+fb(i,1))) 
        Sigma(2,2) = Sigma(2,2) - (x_rod(i,2)*(fs(i,2)+fb(i,2))) 
        Sigma(2,3) = Sigma(2,3) - (x_rod(i,2)*(fs(i,3)+fb(i,3))) 

        Sigma(3,1) = Sigma(3,1) - (x_rod(i,3)*(fs(i,1)+fb(i,1))) 
        Sigma(3,2) = Sigma(3,2) - (x_rod(i,3)*(fs(i,2)+fb(i,2))) 
        Sigma(3,3) = Sigma(3,3) - (x_rod(i,3)*(fs(i,3)+fb(i,3))) 

        ! ! brownian stress
        ! ! r(:) = x(i,:)
        ! i_rod = connect(i,1) !what rod the bead belongs to
        ! bead_0 = def_rods(i_rod,1) !first bead of the rod
        ! bead_f = def_rods(i_rod,2) !last bead of the rod
        ! cm(1) = sum(x_rod(bead_0:bead_f,1))/bprod !calculate center of mass of the rod
        ! cm(2) = sum(x_rod(bead_0:bead_f,2))/bprod !calculate center of mass of the rod
        ! cm(3) = sum(x_rod(bead_0:bead_f,3))/bprod !calculate center of mass of the rod
        ! r(:) = x_rod(i,:) - cm !bead position relative to the rod

        ! Sigma_b(1,1) = Sigma_b(1,1) - (r(1)*f_brownian(i,1)) 
        ! Sigma_b(1,2) = Sigma_b(1,2) - (r(1)*f_brownian(i,2)) 
        ! Sigma_b(1,3) = Sigma_b(1,3) - (r(1)*f_brownian(i,3)) 

        ! Sigma_b(2,1) = Sigma_b(2,1) - (r(2)*f_brownian(i,1)) 
        ! Sigma_b(2,2) = Sigma_b(2,2) - (r(2)*f_brownian(i,2)) 
        ! Sigma_b(2,3) = Sigma_b(2,3) - (r(2)*f_brownian(i,3)) 

        ! Sigma_b(3,1) = Sigma_b(3,1) - (r(3)*f_brownian(i,1)) 
        ! Sigma_b(3,2) = Sigma_b(3,2) - (r(3)*f_brownian(i,2)) 
        ! Sigma_b(3,3) = Sigma_b(3,3) - (r(3)*f_brownian(i,3)) 
    end do
    Sigma = Sigma/nrods
    Sigma_b = Sigma_b/nrods
end subroutine comp_stress

!====================================================================
!                           PRINTING OUTPUT
!====================================================================
subroutine print_output()
implicit none
real*8 :: prod(3)

if(nrods .eq. 1)then
    prod(:) = x_rod(bprod,:) - x_rod(1,:)
    prod = prod/sqrt(prod(1)**2 + prod(2)**2 + prod(3)**2 )
    write(36,"(10es12.3)")t, 1.0d0, prod
else 
    write(36,"(10es12.3)")t, 1.0d0, s_eig(1,2:4)
end if

write(929,"(19es19.10)")t, Sigma(1,1),Sigma(1,2),Sigma(1,3),&
                            Sigma(2,1),Sigma(2,2),Sigma(2,3),&
                            Sigma(3,1),Sigma(3,2),Sigma(3,3),&
                            Sigma_b(1,1),Sigma_b(1,2),Sigma_b(1,3),&
                            Sigma_b(2,1),Sigma_b(2,2),Sigma_b(2,3),&
                            Sigma_b(3,1),Sigma_b(3,2),Sigma_b(3,3)
! visor 
write(93,"(A, i10, A, es12.3, A, f12.8)")'iteration: ', counter, '    time= ', t, '    execution % ' ,t/t_end*100.0

end subroutine print_output

! ==============================================================================
!                 GRADIENT CONJUGATE METHOD W/ NGB STRUCTURE
! ==============================================================================
subroutine bgc_hi_ngb(A, b, x)
    implicit none
    real*8, intent(in) :: A(np,np,3,3), b(np,3)
    real*8,intent(out) :: x(np,3)
    real*8 :: x0(np,3), Ax0(np,3), r(np,3),r0(np,3),pk(np,3), p0(np,3), Ap(np,3), pAp, r0r0, rr
    real*8 :: alfa, beta
    integer :: i,j,p

    x0 = b/A(1,1,1,1) !initial guess is the brownian force w/o HI
    x = x0

    !compute Ax0
    Ax0 = 0.0d0
    do i=1,np
        Ax0(i,1) = Ax0(i,1) + A(i,i,1,1)*x0(i,1) + A(i,i,1,2)*x0(i,2) + A(i,i,1,3)*x0(i,3)
        Ax0(i,2) = Ax0(i,2) + A(i,i,2,1)*x0(i,1) + A(i,i,2,2)*x0(i,2) + A(i,i,2,3)*x0(i,3)
        Ax0(i,3) = Ax0(i,3) + A(i,i,3,1)*x0(i,1) + A(i,i,3,2)*x0(i,2) + A(i,i,3,3)*x0(i,3)
        p=1
        do while(Hngb(i,p) .ne. 0)
            j = Hngb(i,p)
            if(i .ne. j)then
                Ax0(i,1) = Ax0(i,1) + A(i,j,1,1)*x0(j,1) + A(i,j,1,2)*x0(j,2) + A(i,j,1,3)*x0(j,3)
                Ax0(i,2) = Ax0(i,2) + A(i,j,2,1)*x0(j,1) + A(i,j,2,2)*x0(j,2) + A(i,j,2,3)*x0(j,3)
                Ax0(i,3) = Ax0(i,3) + A(i,j,3,1)*x0(j,1) + A(i,j,3,2)*x0(j,2) + A(i,j,3,3)*x0(j,3)
            end if
            p=p+1
        end do
    end do
    r0 = b - Ax0
    p0 = r0

    do while(norm2(r0)*A(1,1,1,1) .gt. 1.0d-5)

        !compute Apk
        Ap = 0.0d0
        do i=1,np
            Ap(i,1) = Ap(i,1) + A(i,i,1,1)*p0(i,1) + A(i,i,1,2)*p0(i,2) + A(i,i,1,3)*p0(i,3)
            Ap(i,2) = Ap(i,2) + A(i,i,2,1)*p0(i,1) + A(i,i,2,2)*p0(i,2) + A(i,i,2,3)*p0(i,3)
            Ap(i,3) = Ap(i,3) + A(i,i,3,1)*p0(i,1) + A(i,i,3,2)*p0(i,2) + A(i,i,3,3)*p0(i,3)
            p=1
            do while(Hngb(i,p) .ne. 0)
                j = Hngb(i,p)
                if(i .ne. j)then
                    Ap(i,1) = Ap(i,1) + A(i,j,1,1)*p0(j,1) + A(i,j,1,2)*p0(j,2) + A(i,j,1,3)*p0(j,3)
                    Ap(i,2) = Ap(i,2) + A(i,j,2,1)*p0(j,1) + A(i,j,2,2)*p0(j,2) + A(i,j,2,3)*p0(j,3)
                    Ap(i,3) = Ap(i,3) + A(i,j,3,1)*p0(j,1) + A(i,j,3,2)*p0(j,2) + A(i,j,3,3)*p0(j,3)
                end if
                p=p+1
            end do
        end do

        !compute pAp and rr
        pAp = 0.0d0
        r0r0 = 0.0d0
        do i=1,np
            pAp = pAp + p0(i,1)*Ap(i,1) + p0(i,2)*Ap(i,2) + p0(i,3)*Ap(i,3)
            r0r0 = r0r0 + r0(i,1)*r0(i,1) + r0(i,2)*r0(i,2) + r0(i,3)*r0(i,3)
        end do
        alfa = r0r0/pAp

        x = x0 + alfa*p0
        r = r0 - alfa*Ap

        rr = 0.0d0
        do i=1,np
            rr = rr + r(i,1)*r(i,1) + r(i,2)*r(i,2) + r(i,3)*r(i,3)
        end do
        beta = rr/r0r0

        pk = r + beta*p0

        x0 = x
        p0 = pk
        r0 = r
    end do

end subroutine bgc_hi_ngb

end module pos_processing