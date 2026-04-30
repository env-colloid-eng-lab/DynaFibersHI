module math_mod
implicit none

contains 

!=================================================================
!      TRANSFORM UNIFOFM DISTRIBUTION INTO NORMAL DISTRIBUTION
!=================================================================
subroutine gaussian_dist(np, rand_vec, rand_gauss)
implicit none
integer, intent(in) :: np ! number of particles
real*8, intent(in) :: rand_vec(1:np,1:3,1:2) ! random numbers from uniform distribution
real*8, intent(out) :: rand_gauss(1:np,1:3)  ! random numbers from gaussian distribution
integer :: i
real*8 :: pi

pi = 3.14159265359

do i=1,np
    rand_gauss(i,1) = sqrt(-2.0d0*log(rand_vec(i,1,1)))*cos(2.0d0*pi*rand_vec(i,1,2))
    rand_gauss(i,2) = sqrt(-2.0d0*log(rand_vec(i,2,1)))*cos(2.0d0*pi*rand_vec(i,2,2)) 
    rand_gauss(i,3) = sqrt(-2.0d0*log(rand_vec(i,3,1)))*cos(2.0d0*pi*rand_vec(i,3,2))
end do

end subroutine gaussian_dist

!=============================================================== 
!                     MATRIX DOT VECTOR
!===============================================================
subroutine mat_dot_vec(np, A, b, x)
    implicit none
    integer, intent(in) :: np
    real*8, intent(in) :: A(np,np,3,3), b(np,3)
    real*8,intent(out) :: x(np,3)
    integer :: i, j
    
    x = 0.0d0
    do i=1,np
        do j=1, np
            x(i,1) = x(i,1) + A(i,j,1,1)*b(j,1) + A(i,j,1,2)*b(j,2) + A(i,j,1,3)*b(j,3)
            x(i,2) = x(i,2) + A(i,j,2,1)*b(j,1) + A(i,j,2,2)*b(j,2) + A(i,j,2,3)*b(j,3)
            x(i,3) = x(i,3) + A(i,j,3,1)*b(j,1) + A(i,j,3,2)*b(j,2) + A(i,j,3,3)*b(j,3)
        end do
    end do

end subroutine mat_dot_vec

! ===========================================================
!                  VECTOR  DOT VECTOR
! ===========================================================
subroutine vec_dot_vec(np, a, b, x)
    implicit none
    integer, intent(in) :: np
    real*8, intent(in) :: a(np,3), b(np,3)
    real*8,intent(out) :: x
    integer :: i
    
    x = 0.0d0
    do i=1,np
        x = x + a(i,1)*b(i,1) + a(i,2)*b(i,2) + a(i,3)*b(i,3) 
    end do

end subroutine vec_dot_vec

! ===========================================================
!                   CONJUGATED GRADIENT
!============================================================
subroutine bcg(np, A, b, x)
    implicit none
    integer, intent(in) :: np
    real*8, intent(in) :: A(np,np,3,3), b(np,3)
    real*8,intent(out) :: x(np,3)
    real*8 :: r0(np,3), r(np,3), x0(np,3)
    real*8 :: p0(np,3), p(np,3), Ap(np,3), Ax0(np,3)
    real*8 :: alpha, beta, r0r0, rr, pAp

    x0 = b/A(1,1,1,1) !initial guess is the brownian force w/o HI
    x = x0
    call mat_dot_vec(np, A, x0, Ax0) ! calc A \dot x0
    r0 = b - Ax0 !ro <- b - Ax0
    p0 = r0
    do while(norm2(r0)*A(1,1,1,1) .gt. 1.0d-2)
        !calc alpha
        call vec_dot_vec(np, r0, r0, r0r0)
        call mat_dot_vec(np, A, p0, Ap) ! A_dot_v = Ap0
        call vec_dot_vec(np, p0, Ap, pAp) 
        alpha = r0r0/pAp
        x = x0 + alpha*p0
        r = r0 - alpha*Ap
        write(*,*)norm2(r)
        call vec_dot_vec(np, r, r, rr)
        beta = rr/r0r0
        p = r + beta*p0
        p0 = p
        x0 = x
        r0 = r
    end do

end subroutine bcg

! ============================================================
!           FINDING EIGENVECTORS FOR 3X3 TENSORS
! ============================================================
subroutine eigenvec_S(N, M, eig)
    implicit none
    integer,intent(in) :: N
    real*8, intent(in) :: M(1:N,1:N)
    real*8, intent(out) :: eig(3,4)
    integer :: i,j, it
    real*8 :: vo(1:N), vn(1:N)
    real*8 :: err
    real*8 :: vo_dot_vn
    real*8 :: M_lmin(1:N,1:N)
        
    call RANDOM_NUMBER(vo)
    vo = vo/norm2(vo)
    err = 1.0d0;
    it = 0;
    do while(err .gt. 1.0d-3)
        it = it+1;
        vn = 0.0d0;
        do i=1,N
            do j=1,N
                vn(i) = vn(i) + M(i,j)*vo(j)
            end do
        end do 
        vo_dot_vn = 0.0d0
        do i=1,N
            vo_dot_vn = vo_dot_vn + vn(i)*vo(i)
        end do  
        err = abs(vo_dot_vn/norm2(vn) - 1.0d0)
        vo = vn
        vo = vo/norm2(vo);
        if(it .gt. 200)then
            write(*,*)"THE PROGRAM CAN NOT FIND THE UPPER EIGEN VALUE."
            STOP
        end if
    end do
    eig(1,1) = vo_dot_vn
    eig(1,2:4) = vo
    ! Finding the lower eigenvalue
    M_lmin = M 
    do i=1,N
        M_lmin(i,i) = M_lmin(i,i) - eig(1,1)
    end do

    call RANDOM_NUMBER(vo)
    vo = vo/norm2(vo)

    err = 1.0d0
    it = 0

    do while(err .gt. 1.0d-3)
        it = it+1;
        vn = 0.0d0;
        do i=1,N
            do j=1,N
            vn(i) = vn(i) + M_lmin(i,j)*vo(j);
            end do
        end do
        
        vo_dot_vn = 0.0d0
        do i=1,N
            vo_dot_vn = vo_dot_vn + vo(i)*vn(i)
        end do
        err = abs((abs(vo_dot_vn/norm2(vn))) - 1.0d0)
        vo = vn
        vo = vo/norm2(vo);

        if(it .gt. 100)then
            write(*,*)"THE PROGRAM CAN NOT FIND THE LOWER EIGEN VALUE."
        end if
    end do
    
    eig(3,1) = vo_dot_vn + eig(1,1)
    eig(3,2:4) = vo

    ! we now compute the medium eigenvector from the other two
    ! the trace of S must be equal to the unit
    eig(2,1) = 1.0d0 - eig(1,1) - eig(3,1)
    eig(2,2) = eig(1,3)*eig(3,4) - eig(1,4)*eig(3,3)
    eig(2,3) = eig(1,4)*eig(3,2) - eig(1,2)*eig(3,4)
    eig(2,4) = eig(1,2)*eig(3,3) - eig(1,3)*eig(3,2)

    !check direction of the second eigen vector
    vo(1) = M(1,1)*eig(2,2) + M(1,2)*eig(2,3) + M(1,3)*eig(2,4) 
    vo(2) = M(2,1)*eig(2,2) + M(2,2)*eig(2,3) + M(2,3)*eig(2,4)
    vo(3) = M(3,1)*eig(2,2) + M(3,2)*eig(2,3) + M(3,3)*eig(2,4)
    
    vo_dot_vn = vo(1)*eig(2,2) + vo(2)*eig(2,3) + vo(3)*eig(2,4)
    if(vo_dot_vn .lt. 0.0d0)then
        eig(2,2:4) = -eig(2,2:4)
    end if

end subroutine eigenvec_S

end module math_mod