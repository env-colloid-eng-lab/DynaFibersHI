module set_mod
use global_mod
use ngbbox_mod
implicit none

contains 

! ++++++++++++++++++++ READ INPUT FILE ++++++++++++++++++++
subroutine read_data()
implicit none

! + INPUT DATA
namelist /system_size/ Lx, Ly, Lz, nrods, bprod
namelist /box_structure/ box_size, r_ngb, Hr_ngb, nbg_updt, Hnbg_updt
namelist /rods_paramaters/ ks, kb, kc, g, temp, aligned, hydrodynamic, interrod_hi, BD_method, shear, gamma, jeffery
namelist /simulation_parameters/ t_end, dt, plt_freq, dump, seed_in, ori_sample
! + READ INOUT FILE
write(in_file,"(A)")'input.txt'             !file name
open(unit=210, file=in_file, status='old')  !open file
read(210,nml=system_size)                   !read system size
read(210,nml=box_structure)                 !read box structure
interrod_hi = .true.                        ! default for existing input files
read(210,nml=rods_paramaters)               !read rods parameters
read(210,nml=simulation_parameters)         !read simulation parameters
close(unit=210)                             !close file
! + COMPUTE NUMBER OF BOXES
call calculate_boxes() !compute number of boxes based on box size and system size (ngbbox_mod)
! + ALLOCATING MEMORY
np = nrods*bprod                                    !total number of beads 
allocate(x(1:np,1:3), x_rod(1:np,1:3), u(1:np,1:3)) !positions and velocity vectors
allocate(rodx(1:nrods,1:3), p_rod(1:nrods,1:3))     !rods positions and orientations vector
allocate(ft(1:np,1:3), fb(1:np,1:3), fs(1:np,1:3), fc(1:np,1:3), fg(1:np,1:3)) !forces vectors
allocate(rand_vec(1:np,1:3,1:2), rand_gauss(1:np,1:3), noise(1:np,1:3)) !random variables for BD 
allocate(Mob(1:np,1:np,1:3,1:3), C_TEA(1:np,1:3))   !HI and BD vectors
!rods connect and definition
allocate(connect(1:np,3))       !to which rod each bead belongs to, and their rod ngbs. Respectivelly: 1,2,3
allocate(def_rods(1:nrods,2))   !rods' first and last beads
!neighboring and boxes structure
allocate(ngb(1:np,1:200))                        !beads neighbors
allocate(boxes(1:nbox_x,1:nbox_y,1:nbox_z,1:50)) !boxes in the system
allocate(bead_box(1:np,1:3))                     !to what box the bead belongs
allocate(Hngb(1:np,1:np))                        !HI neighbors
allocate(rodngb(1:nrods,1:nrods))                !rods neighbors
! Identity tensor
idt = 0;
idt(1,1) = 1; idt(2,2) = 1; idt(3,3) = 1;

end subroutine read_data

! ++++++++++++++++++++ CREATE RODS ++++++++++++++++++++
subroutine creating_rods
implicit none
real*8 :: r(3), rmod
integer :: i, j, n 
character(len=30) :: filename
integer :: n_sample
real,allocatable :: sample(:,:) 
logical :: exists
real :: dump(3)
integer :: dump_i
real :: randf
integer :: randi

! + READ RODS ORIENTATION SAMPLE FILE
n_sample = 0
if(ori_sample)then
    write(filename,"(A)")'/sample.txt'
    inquire(file="sample.txt", exist=exists)
    if (exists) then
        open(unit=339, file="sample.txt", status="old", action="read")
        read(339,"(i9)")n_sample
        write(*,*)n_sample
        allocate(sample(n_sample,3))
        do i=1,n_sample
            read(339,"(i6, 6f12.5)")dump_i, dump(1:3), sample(i,1:3)
            sample(i,1:3) = sample(i,1:3)/sqrt(sample(i,1)**2 + sample(i,2)**2 + sample(i,3)**2)                  
        end do
    else
        write(*,*)" "
        write(*,*)"THE SAMPLE FILE IS NOT PRESNT IN THE DIRECTORY!"
        write(*,*)"SYSTEM WILL BE INITIATE USING CONFIGURATION IN INPUT.TXT"
        write(*,*)" "
        n_sample = 0
    end if
end if
! + CREATE ROD BY ROD
n = 0  !counting beads
do i=1,nrods
    ! + Rods orientation
    if(n_sample .ne. 0)then
        !get orientation from sample file         
        call RANDOM_NUMBER(randf)
        randi = floor(randf*(n_sample-1.0d0))+1
        r(1:3) = sample(randi,1:3)
    else
        !rods random orientation 
        call RANDOM_NUMBER(r(1:3))  
        r(1) = r(1)-0.5d0; r(2) = r(2)-0.5d0; r(3) = r(3)-0.5d0;
        if(aligned)then             !make rods intially oriented 
            r(1) = 1.0d0; r(2) = 0.0d0; r(3) = 0.0d0;
            if(i .eq. nrods .and. nrods .ne. 1)then    !include a seed rod for tumbling cascade
                r(1) = 1.0; r(2) = 0.0; r(3) = -0.2;
            end if
        end if
        !normalize orientation
        rmod = sqrt(r(1)**2 + r(2)**2 + r(3)**2)
        r = r/rmod
    end if
    !creating the beads
    do j=1,bprod
        n = n+1
        if(j .eq. 1)then
            ! + Random position for the rod's first bead
            call RANDOM_NUMBER(x(n,1:3))
            x(n,1) = (x(n,1)-0.5d0)*Lx !bead x position
            x(n,2) = (x(n,2)-0.5d0)*Ly !bead y position
            x(n,3) = (x(n,3)-0.5d0)*Lz !bead z position
            def_rods(i,1) = n !first bead of rod i
            connect(n,1) = i ! saving to which rod the bead belongs to
            connect(n,2) = 0 ! tells me who is "left" ngb bead
            connect(n,3) = n+1 ! tells me who is "right" ngb bead
        else
            ! + creating the rest of the rod's beads based on the rods orientation
            x(n,1) = x(n-1,1) + 2.0d0*r(1)
            x(n,2) = x(n-1,2) + 2.0d0*r(2)
            x(n,3) = x(n-1,3) + 2.0d0*r(3)
            connect(n,1) = i ! saving to which rod the bead belongs to
            connect(n,2) = n-1 ! the bead is not at the end of the filament
            connect(n,3) = n+1
        end if
    end do
    def_rods(i,2) = n ! last bead of rod i
    connect(n,3) = 0  ! Corrigendum: the bead is at the end of the filament
end do 
! + INITIATE THE X_ROD VECTOR
x_rod = x
   
end subroutine creating_rods

! ++++++++++++++++++++ CREATE OUTPUT FILES ++++++++++++++++++++
subroutine organize_output
implicit none
integer :: n, i
integer :: n_case !this is a random number to label different cases
real*8 ::  case_rand
integer ::  clock
integer, allocatable :: seed(:)
character(len=30) :: filename

CALL RANDOM_SEED(size = n)
ALLOCATE(seed(n))

CALL SYSTEM_CLOCK(COUNT=clock)
if (seed_in .eq. -1) then
    seed = clock + 37 * (/ (i - 1, i = 1, n) /)
else 
    seed = seed_in + 37 * (/ (i - 1, i = 1, n) /)
end if

CALL RANDOM_SEED(PUT = seed)
DEALLOCATE(seed)

call RANDOM_NUMBER(case_rand)
n_case = int(case_rand*1000)
n_case = n_case + 10000
write(filename,"(A,i5)")'case-',n_case
call system('mkdir -p ' //filename)
write(filename,"(A,i5,A)")'case-',n_case,'/output.ovt'
open(unit=11, file=filename)
write(filename,"(A,i5,A)")'case-',n_case,'/rod_geo.ovt'
open(unit=13, file=filename)
write(filename,"(A,i5,A)")'case-',n_case,'/geometry.txt'
open(unit=36, file=filename)
write(filename,"(A,i5,A)")'case-',n_case,'/execution.log'   
open(unit=93, file=filename)
write(filename,"(A,i5,A)")'case-',n_case,'/stress.txt'
open(unit=929, file=filename)

end subroutine organize_output

end module set_mod
