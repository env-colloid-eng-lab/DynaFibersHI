module ngbbox_mod
use global_mod
use periodic_mod
use routine_mod
implicit none

contains 

!==================================================================================
!       CALCULATING THE NUMBER OF BOXES IN EACH DIRECTION AND THE BOX SIZE
!==================================================================================
subroutine calculate_boxes()
    implicit none
    
    !calculating the short range boxes
    nbox_x = floor(Lx/box_size); lbox_x = Lx/nbox_x
    nbox_y = floor(Ly/box_size); lbox_y = Ly/nbox_y
    nbox_z = floor(Lz/box_size); lbox_z = Lz/nbox_z

end subroutine calculate_boxes

!==================================================================================
!                   ALLOCATING THE BEADS INSIDE THE BOXES
!==================================================================================
subroutine bead2box()
    implicit none
    integer :: i, j ! auxiliary integers for loops
    integer :: Ib, Kb, Jb ! auxiliary integers to define the box
    real*8 :: delta_x ! auxiliary for the deformation of the box in the x direction due to shear, to calculate the box at which the bead belongs to
    
    bead_box = 0 ! reset the box at which each bead belongs to
    boxes = 0    ! reset the boxes
    do i=1,np
        Kb = floor((x(i,3)+Lz*0.5d0)/lbox_z) + 1
        Jb = floor((x(i,2)+Ly*0.5d0)/lbox_y) + 1
        delta_x = strain*(x(i,3))
        Ib = floor((x(i,1)+Lx*0.5d0-delta_x)/lbox_x) + 1 ! the bead is in the Ib-th box 
        
        if(Kb .gt. nbox_z)then; Kb=nbox_z; end if;
        if(Kb .lt. 1)then; Kb=1; end if;
        if(Jb .gt. nbox_y)then; Jb=nbox_y; end if;
        if(Jb .lt. 1)then; Jb=1; end if;
        if(Ib .gt. nbox_x)then; Ib=nbox_x; end if;
        if(Ib .lt. 1)then; Ib=1; end if;

        j = 1
        do while(boxes(Ib,Jb,Kb,j) .ne. 0 .and. j .lt. np)
            j = j + 1
        end do
        boxes(Ib,Jb,Kb,j) = i 

        !I can acces to what box the bead belongs looking to the bead
        bead_box(i,1) = Ib
        bead_box(i,2) = Jb
        bead_box(i,3) = Kb
    end do

end subroutine bead2box

!=================================================================
!                CREATING THE BEADS NEIGHBORING LIST
!=================================================================
subroutine ngb_list_v2()
    implicit none
    integer :: bx, by, bz
    integer :: bbx, bby, bbz
    integer :: bnx, bny, bnz
    integer :: a, cnt, p, b
    integer :: i
    real*8 :: r(3), rmod, xa(3), xb(3)
    
    !Creating neighboring list
    ngb = 0

    !Running through all beads
    do i=1,np
        a = i !we're setting a as the testing particle
        cnt = 0 !count the number of ngbs
        !getting the box at which the bead belongs to
        bx = bead_box(i,1)
        by = bead_box(i,2)
        bz = bead_box(i,3)
        !running over the neighbor boxes
        do bnx=bx-1,bx+1
            do bny=by-1,by+1
                do bnz=bz-1,bz+1
                    !running through the elements (p) of the neighbor boxes
                    bbx = bnx
                    if(bbx .gt. nbox_x)then; bbx = bbx-nbox_x; end if; 
                    if(bbx .lt. 1)then; bbx = bbx+nbox_x; end if; 
                    bby = bny
                    if(bby .gt. nbox_y)then; bby = bby-nbox_y; end if; 
                    if(bby .lt. 1)then; bby = bby+nbox_y; end if; 
                    bbz = bnz
                    if(bbz .gt. nbox_z)then; bbz = bbz-nbox_z; end if; 
                    if(bbz .lt. 1)then; bbz = bbz+nbox_z; end if; 
                    p = 1
                    do while(boxes(bbx,bby,bbz,p) .ne. 0 .and. p .le. np)
                        b = boxes(bbx,bby,bbz,p)
                        !calculate the distance bewteen a and b accnting for periodic bc
                        xa = x(a,:)
                        xb = x(b,:)
                        call calc_r_p(xa, xb, r, rmod)   
                        if(rmod .le. r_ngb .and. a .ne. b)then
                            cnt = cnt + 1
                            ngb(a,cnt) = b
                        end if
                        p = p+1
                    end do
                end do
            end do    
        end do
    end do

end subroutine ngb_list_v2

!=================================================================
!          CREATING THE RODS NEIGHBORING LIST FOR HI
!=================================================================
subroutine ngb_rods()
    implicit none
    integer :: ni, nj
    integer :: cnt
    real*8 :: r(3), rmod, xi(3), xj(3)
    
    !Creating neighboring rods list
    rodngb = 0
    ! hydro_ngb_list adds all same-rod pairs independently of this list.
    ! The short-range contact list is separate.
    if (.not. interrod_hi) return

    do ni=1,nrods
        xi  = rodx(ni,:)
        cnt = 1
        do nj=1,nrods
            if(ni .ne. nj)then
                xj  = rodx(nj,:)
                call calc_r_p(xi, xj, r, rmod)   
                if(rmod .le. Hr_ngb)then
                    rodngb(ni,cnt) = nj
                    cnt = cnt + 1
                end if
            end if
        end do
    end do

end subroutine ngb_rods

!===========================================================================
! CREATING THE BEADS HI NEIGHBORING LIST BEASED ON THE RODS NEIGHBORING LIST
!===========================================================================
subroutine hydro_ngb_list()
implicit none
integer :: i, j, p
integer :: ri, rj
integer :: cnt
integer :: b0, bf

!Creating hydrodynamic neighboring list
Hngb = 0

do i=1,np               !loop over all beads
    cnt = 0             !counting neighbors
    ri = connect(i,1)   !to what rod bead i belongs to
    b0 = def_rods(ri,1); bf = def_rods(ri,2); !first and last beads of the rod
    do j=b0,bf !make all beads in the rod neighbor of bead i
        if(i .ne. j)then
            cnt=cnt+1   !update conting neighbors
            Hngb(i,cnt)=j !define j as a neighbor
        end if
    end do 
    
    p = 1
    do while(rodngb(ri,p) .ne. 0)
        rj = rodngb(ri,p)
        if(rj .ne. ri)then
            b0 = def_rods(rj,1); bf = def_rods(rj,2); 
            do j=b0,bf
                if(i .ne. j)then
                    cnt=cnt+1
                    Hngb(i,cnt) = j
                end if
            end do 
        end if
        p=p+1
    end do
end do 

end subroutine hydro_ngb_list

end module ngbbox_mod