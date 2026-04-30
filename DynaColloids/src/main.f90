! =================================================================================
!                                 Dynacolloids
! Brownian Dynamics for elastic filaments with long range HI and shear periodic BC 
!                    Author: Lucas Hildebrand Pires da Cunha            
!      Filiation: Institute for Soft Matter Sytheseis and Metrology (ISMSM)
!                  Georgetown University, Washington, DC, USA 
!              Email: lh1063@georgetown.edu / lucashilde@gmail.com
!         Acknowledgment: ISMSM-NIST Postdoctoral Fellowship (2023-2026)
! =================================================================================

program main
use global_mod       ! module for global variables
use set_mod          ! module to setup the simulation
use periodic_mod     ! module for periodic boundary conditions calculations
use ngbbox_mod       ! module for boxes and neighboring lists
use routine_mod      ! module for routines to compute forces, stress, etc
use forces_mod       ! module to compute forces
use hydrodynamic_mod ! module to compute mobility matrix and Brownian motion with HI
use math_mod         ! module for math routines, such as gaussian distribution
use pos_processing   ! module for post-processing, such as computing the second moment orientation tensor, pp
implicit none 
integer :: i         ! auxiliary integer for loops
real*8 :: tic, toc   ! auxiliary variables to compute execution time

call cpu_time(tic)   !start counting execution time

! =============================================================================
!                           SETTING UP SIMULATION 
! =============================================================================
call read_data()            ! read the input file and set the parameters (set_mod)
call organize_output()      ! organize the output files and print the header (set_mod)
call creating_rods()        ! create the rods by setting the position of the beads in each rod (set_mod)
call periodicity_t0()       ! set the periodicity of the box at t = 0 (periodic_mod)
strain = 0.0d0              ! guarantee zero strain at t = 0 
call bead2box()             ! organize the beads into boxes for neighbor structures (ngbbox_mod)
call ngb_list_v2()          ! reset beads neighbor list for short range interactions (ngbbox_mod)
if (hydrodynamic)then       ! if hydrodynamic interactions are on, we need to set the neighbor list for HI as well
    call rod_position()     ! get the rods' position in the box based on the position of the beads (routine_mod)
    call ngb_rods()         ! reset rods neighbor list to use in HI neighbor structure (ngbbox_mod)
    call hydro_ngb_list()   ! reset HI neighbor list using neighbor rods (ngbbox_mod)
else                        ! if no hydrodynamic interactions, we can set the mobility matrix for the free draining case
    Mob = 0.0d0
    do i=1,np
        Mob(i,i,1:3,1:3) = idt/(6.0d0*pi) ! set the mobility matrix for the free draining case
    end do 
end if
call relax_t0()             ! relax the system at t = 0 by evolving the system for a few steps without recording data (set_mod)

! =============================================================================
!                           TIME EVOLUTION
! =============================================================================
t_dump = 0.0d0; t_plt_freq = 0.0d0;         ! auxiliary for time evolution and output
t_adp = dt                                  ! auxiliary time for saving prescribed time step
counter = 0                                 ! auxiliary for counting iterations
strain = 0.0d0                              ! auxiliary for strain, to keep track of the deformation of the box
if(shear .eqv. .false.)then;                !dot gamma equal zero if shear is off
    gamma = 0.0d0; 
end if; 

! Starting the time evolution of the system
t = 0.0d0                                   ! initial time
do while(t .le. t_end)                      ! loop over time steps until the end of the simulation time
    counter = counter + 1                   ! update counter for time step
    ! + UPDATE NEIGHBORING STRUCTURES   
    if(mod(counter,nbg_updt) .eq. 0)then    ! re-organizing ngb list for short range interactions at a certain frequency (nbg_updt)
        call bead2box()                     ! organize the beads into boxes for neighbor structures (ngbbox_mod)
        call ngb_list_v2()                  ! reset beads neighbor list for short range interactions (ngbbox_mod)
    end if
    ! + UPDATE RODS NEIGHBORING STRUCTURES FOR HI
    if(mod(counter,Hnbg_updt) .eq. 0)then   ! re-organizing ngb list for hydrodynamic interactions at a certain frequency (Hnbg_updt)
        if (hydrodynamic)then               
            call rod_position()             ! get the rods' position in the box based on the position of the beads (routine_mod)
            call ngb_rods()                 ! reset rods neighbor list to use in HI neighbor structure (ngbbox_mod)
            call hydro_ngb_list()           ! reset HI neighbor list using neighbor rods (ngbbox_mod)
        end if
    end if
    ! + COMPUTE FORCES
    ft = 0.0d0; fb = 0.0d0; fs = 0.0d0; fc = 0.0d0; fg = 0.0d0; fg(:,3) = -g ! reinitiate forces to zero, and set gravity force if g is not zero
    energy = 0.0d0; ! reinitiate energy to zero, to be computed in the forces routines (forces_mod)
    call compute_rods_forces()      ! compute elastic forces in the rods (forces_mod)
    call compute_contact_forces()   ! compute contact forces between beads (forces_mod)
    ! + STOCHASTICITY AND HI 
    call RANDOM_NUMBER(rand_vec)    ! get a uniform random vector to be used to compute the Brownian motion (math_mod)
    call gaussian_dist(np, rand_vec, rand_gauss)    ! get a gaussian distribution from the uniform random vector (math_mod)
    if(hydrodynamic)then    ! if hydrodynamic interactions are on, we need to compute the mobility matrix and the Brownian motion with HI
        ! call mobility_matrix()    !calculate mobility matrix for all beads interactions (hydrodynamic_mod)
        call mobility_matrix_ngb()  !calculate mobility matrix based on hi ngb list (hydrodynamic_mod)
        ! Brownian motion with HI
        if(BD_method .eq. 1)then   ! FDT using the method of TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668 (hydrodynamic_mod)
            call BD_TEA_v2_ngb(counter) !calculate Brownian motion to obey Fluctuation Dissipation Theorem (hydrodynamic_mod)
        else ! Brownian motion not obeying FDT with HI (not recommended)
            noise = rand_gauss*dsqrt(2.0d0*temp*dt*Mob(1,1,1,1)) 
        end if
    else
        noise = rand_gauss*dsqrt(2.0d0*temp*dt*Mob(1,1,1,1)) ! Brownian motion for the free draining case
    end if
    ! + EVOLVE BEADS IN TIME
    call compute_vel()      ! compute the velocity of the beads based on the forces and mobility matrix (routine_mod)
    call evolve_x()         ! evolve the position of the beads based on the velocity, Brownian motion, and possible Jeffery orbit corrections (routine_mod)
    call periodic_bc()      ! apply shear periodic boundary conditions to the beads (periodic_mod)
    ! + POS-PROCESSING AND OUTPUT
    call print_config()     ! print the configuration of the system at a certain frequency (plt_freq)
    if(t_dump .ge. dump*t_adp .or. counter .eq. 1)then  
        ! call comp_pp()      ! compute the second moment orientation tensor, pp (pos_processing)
        ! call eigenvec_S(3, pp_tensor, s_eig) ! compute the eigenvalues and eigenvectors of the second moment orientation tensor, pp (math_mod)
        call comp_stress()  ! compute the system's stress (pos_processing)
        ! nematic  = 1.0d0 !calculate nematic order
        call print_output() ! print the output of the system at a certain frequency (dump)
        write(*,"(A, es12.3, A, f12.8)")'time= ', t, '    execution % ' ,t/t_end*100.0 ! print the percentage of execution time as a visor 
        t_dump = 0.0d0 ! reset auxiliary for dumping time
    end if
    ! + UPDATE TIME AND STRAIN
    t=t+dt                    ! update time by the time step
    t_dump=t_dump+dt          ! update auxiliary for dumping time
    t_plt_freq=t_plt_freq+dt  ! update auxiliary for plotting time
    strain=strain+dt*gamma    ! update strain by the shear rate times the time step
    ! + REORGANIZE THE SHEARED BOX
    if (strain*Lz .ge. Lx)then
        ! Rearanging the beads according to periodic boundary conditions
        do i=1,np ! loop over beads
            if (x(i,1) .gt. Lx*0.5d0)then
                x(i,1) = x(i,1) - Lx
            elseif (x(i,1) .lt. -Lx*0.5d0)then
                x(i,1) = x(i,1) + Lx
            end if  
        end do
        call x_rod_correct() ! correct the position of the rods based on the position of the beads (routine_mod)
        strain = 0.0d0 ! reset strain after rearranging the box
    end if
end do 

! =============================================================================
!                           FINALZING SIMULATION
! =============================================================================
close(unit=11)
close(unit=36)
close(unit=93)

call cpu_time(toc) ! stop counting execution time and print it
write(*,*)'time: ', toc-tic ! print the execution time of the simulation

end program main






