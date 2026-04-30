module periodic_mod
use global_mod
implicit none

contains 

!==========================================================================
!          GET THE DISTANCE BETWEEN TWO PARTICLES W PERIODIC BC
!==========================================================================
subroutine calc_r_p(xa, xb, r, rmod)
    implicit none
    real*8, intent(in) :: xa(3), xb(3)
    real*8, intent(out) :: r(3), rmod
    real*8 :: delx, cz, cdelx, dely, delz
    
    delx = xa(1) - xb(1)
    dely = xa(2) - xb(2)
    delz = xa(3) - xb(3)
    cz = anint(delz/Lz)
    cdelx = delx-cz*strain*Lz
    delx = cdelx-anint(cdelx/Lx)*Lx
    dely = dely-anint(dely/Ly)*Ly
    delz = delz-cz*lz
    
    r(3) = delz
    r(2) = dely
    r(1) = delx
    rmod = sqrt(r(1)**2 + r(2)**2 + r(3)**2)
end subroutine calc_r_p    

!==========================================================================
!       RELOCATING THE BEADS BASED ON PERIODIC BOUNDARY CONDITIONS
!==========================================================================
subroutine periodic_bc()
    implicit none
    integer :: i, p
    integer :: ib, jb, kb

    ! loop through the boxes at the left
    ib=1
    do jb=1,nbox_y
        do kb=1,nbox_z
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,1) .gt. Lx*0.5d0+x(i,3)*strain)then 
                    x(i,1) = x(i,1) - Lx
                elseif(x(i,1) .lt. -Lx*0.5d0+x(i,3)*strain)then
                    x(i,1) = x(i,1) + Lx
                end if
                p=p+1
            end do
        end do
    end do
    ! loop through the boxes at the right
    ib=nbox_x
    do jb=1,nbox_y
        do kb=1,nbox_z
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,1) .gt. Lx*0.5d0+x(i,3)*strain)then 
                    x(i,1) = x(i,1) - Lx
                elseif(x(i,1) .lt. -Lx*0.5d0+x(i,3)*strain)then
                    x(i,1) = x(i,1) + Lx
                end if
                p=p+1
            end do
        end do
    end do
    ! loop through the boxes at the front
    jb=1
    do ib=1,nbox_x
        do kb=1,nbox_z
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,2) .gt. Ly*0.5d0)then 
                    x(i,2) = x(i,2) - Ly
                elseif(x(i,2) .lt. -Ly*0.5d0)then
                    x(i,2) = x(i,2) + Ly
                end if        
                p=p+1
            end do
        end do
    end do
    ! loop through the boxes at the back
    jb=nbox_y
    do ib=1,nbox_x
        do kb=1,nbox_z
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,2) .gt. Ly*0.5d0)then 
                    x(i,2) = x(i,2) - Ly
                elseif(x(i,2) .lt. -Ly*0.5d0)then
                    x(i,2) = x(i,2) + Ly
                end if        
                p=p+1
            end do
        end do
    end do
    ! loop through the boxes at the bottom
    kb=1
    do ib=1,nbox_x
        do jb=1,nbox_y
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,3) .gt. Lz*0.5d0)then 
                    x(i,3) = x(i,3) - Lz
                    x(i,1) = x(i,1) - Lz*strain
                elseif(x(i,3) .lt. -Lz*0.5d0)then
                    x(i,3) = x(i,3) + Lz
                    x(i,1) = x(i,1) + Lz*strain
                end if
                p=p+1
            end do
        end do
    end do
    ! loop through the boxes at the top
    kb=nbox_z
    do ib=1,nbox_x
        do jb=1,nbox_y
            p=1
            do while(boxes(ib,jb,kb,p) .ne. 0)
                i=boxes(ib,jb,kb,p)
                if(x(i,3) .gt. Lz*0.5d0)then 
                    x(i,3) = x(i,3) - Lz
                    x(i,1) = x(i,1) - Lz*strain
                elseif(x(i,3) .lt. -Lz*0.5d0)then
                    x(i,3) = x(i,3) + Lz
                    x(i,1) = x(i,1) + Lz*strain
                end if
                p=p+1
            end do
        end do
    end do
end subroutine periodic_bc

end module periodic_mod