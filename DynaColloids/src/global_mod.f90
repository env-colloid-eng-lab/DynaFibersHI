module global_mod

implicit none
save  !guarantees that all data values declared in this module will be preserved between references in different proc.

integer :: np, nrods, bprod  ! number of beads, number of rods, number of beads per rod
real*8,allocatable :: x(:,:), x_rod(:,:), u(:,:) ! position of the beads in the periodic box, position of the beads in the rods, velocity of the beads
real*8,allocatable :: rodx(:,:) ! position of the rods based on the position of the beads
integer,allocatable :: def_rods(:,:), connect(:,:) ! definition of the rods based on the indices of the first and last beads, connectivity matrix between the beads and rods
real*8,allocatable :: ft(:,:), fb(:,:), fs(:,:), fc(:,:), fg(:,:) ! total force, bending force, stretching force, contact force, gravity force on the beads
real*8 :: Lx, Ly, Lz ! size of the periodic box in the x, y, and z directions

! Mobility matrix for hydrodynamic interactions
real*8,allocatable :: Mob(:,:,:,:) ! mobility matrix for hydrodynamic interactions, with dimensions (np, np, 3, 3) to account for the interactions between all pairs of beads and the 3 components of the forces and velocities
real*8,allocatable :: C_TEA(:,:) ! auxiliary matrix for the method of TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668 to calculate Brownian motion with HI
real*8 :: beta_TEA ! auxiliary variable for the method of TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668 to calculate Brownian motion with HI

! physical parameters
real*8 :: ks, kb, kc ! stretching, bending, and contact stiffness
real*8 :: g ! gravity force
real*8 :: temp ! temperature of the system
logical :: aligned ! flag to set the initial configuration of the rods aligned with the x axis, or randomly oriented
logical :: hydrodynamic ! flag to turn hydrodynamic interactions on or off
logical :: interrod_hi = .true. ! include hydrodynamic coupling between different rods
integer :: BD_method ! flag to choose the method to compute Brownian motion with HI; 1 for the method of TIHAMER GEYER; UWE WINTER -> 2009 JoCP doi.org/10.1063/1.3089668, and 0 for a simple Brownian motion not obeying FDT with HI
logical :: shear ! flag to turn shear on or off
logical :: jeffery ! flag to turn Jeffery orbit correction on or off
real*8 :: gamma, strain ! shear rate, and strain of the system

! auxiliary variables for neighbor lists
integer :: nbox_x, nbox_y, nbox_z ! number of boxes in the x, y, and z directions for the neighbor list construction
real*8 :: box_size, lbox_x, lbox_y, lbox_z ! size of the boxes for the neighbor list construction, and auxiliary variables to compute it based on the number of boxes and the size of the periodic box
real*8 :: r_ngb ! beads neighboring length for the neighbor list construction for contact forces. Must be larger than the contact distance (2.0d0, which is the diameter of the beads) 
integer, allocatable :: ngb(:,:) ! neighbor list for contact forces, with dimensions (np, max_ngb) to account for the neighbors of each bead up to a maximum number of neighbors (max_ngb)
integer, allocatable :: boxes(:,:,:,:) ! auxiliary variable to construct the neighbor list for contact forces
integer, allocatable :: bead_box(:,:) ! tells me to what box the bead belongs
integer :: nbg_updt, Hnbg_updt ! frequency (in time steps unit) to update the neighbor list for contact forces, and the neighbor list for hydrodynamic interactions
real*8 :: Hr_ngb ! rods HI cutoff length for the neighbor list construction for hydrodynamic interactions
integer, allocatable :: rodngb(:,:) ! rods neighbor list to be used in the construction of the beads neighbor list for hydrodynamic interactions
integer, allocatable :: Hngb(:,:) ! beads neighbor list for hydrodynamic interactions

!Post processing
real*8,allocatable :: p_rod(:,:) ! orientation vector of the rods
real*8 :: pp_tensor(1:3,1:3) ! second moment orientation tensor of the system
real*8 :: nematic ! nematic order parameter of the system
real*8 :: s_eig(3,4) ! eigenvalues and eigenvectors of the second moment orientation tensor, pp
real*8 :: Sigma(3,3), Sigma_b(3,3) ! stress tensor of the system
real*8 :: sys_gyr(3,3) ! mean gyration tensor of the system

!Auxiliary variables
real*8,allocatable :: rand_vec(:,:,:), rand_gauss(:,:) ! uniform random vector and the gaussian distribution for the Brownian motion
real*8,allocatable :: noise(:,:) ! Brownian motion
real*8, parameter :: pi = 3.14159265359 ! value of pi
integer :: idt(3,3) ! identity matrix 
integer :: seed_in ! seed for the random number generator
logical :: ori_sample ! flag to sample the initial orientation of the rods for the output

!time variables
real*8 :: t, dt, t_end ! time, time step, end time of the simulation
real*8 :: t_adp, u_ref ! auxiliary variables to save reference time step and maximum velocity for the adaptive time step
integer :: counter ! auxiliary variable to count the time steps
integer :: plt_freq, dump ! frequency to print the configuration of the system, and to print the output data
real*8 :: t_plt_freq, t_dump ! auxiliary variables to count the time for printing the configuration of the system, and for printing the output data

! auxiliary for forces
real*8 :: energy ! total energy of the system, to be computed in the forces routines (forces_mod)
real*8 :: dx(3) ! auxiliary variable for displacement 

!output data
character(len=30) :: in_file ! auxiliary variable to read the input file name

end module global_mod