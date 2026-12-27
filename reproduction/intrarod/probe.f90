! Link with the original module layout in place of main.f90.
program probe
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use global_mod
    use set_mod, only: read_data, creating_rods
    use ngbbox_mod, only: bead2box, ngb_list_v2, ngb_rods, hydro_ngb_list
    use forces_mod, only: compute_contact_forces
    use routine_mod, only: rod_position, compute_vel
    use hydrodynamic_mod, only: mobility_matrix, mobility_matrix_ngb, BD_TEA_v2_ngb
    implicit none
    integer :: mode, i, j
    real*8 :: full_mob(8,8,3,3), list_mob(8,8,3,3), full_fc(8,3)
    logical :: full, same

    call read_data()
    if (.not.interrod_hi) error stop 'omitted interrod_hi must default to true'
    if (nrods/=2 .or. bprod/=4 .or. .not.hydrodynamic .or. BD_method/=1) error stop 'wrong probe input'
    if (min(temp,dt,kc)<=0d0) error stop 'probe needs positive temperature, step and contact stiffness'
    call creating_rods()  ! Use production connectivity, then replace all positions.
    strain=0d0
    x=0d0
    x(1:4,1)=[-3d0,-1d0,1d0,3d0]
    x(5:8,1)=x(1:4,1)
    x(1:4,2)=-0.75d0
    x(5:8,2)= 0.75d0
    x_rod=x

    do mode=1,2
        full=mode==1
        interrod_hi=full
        call bead2box()
        call ngb_list_v2()
        call rod_position()
        call ngb_rods()
        if (count(rodngb/=0)/=merge(2,0,full)) error stop 'wrong rod pairs'
        call hydro_ngb_list()
        call mobility_matrix_ngb()
        if (full) full_mob=Mob
        if (.not.all(ieee_is_finite(Mob))) error stop 'nonfinite mobility'
        do i=1,np
            do j=1,np
                same=connect(i,1)==connect(j,1)
                if (count(Hngb(i,:)==j)/=merge(1,0,i/=j .and. (same.or.full))) error stop 'wrong HI pairs'
                if (same .and. any(Mob(i,j,:,:)/=full_mob(i,j,:,:))) error stop 'intrarod mobility changed'
                if (any(Mob(i,j,:,:)/=0d0) .neqv. (same.or.full)) error stop 'wrong mobility block'
            enddo
        enddo

        ! Four contacts at separation 1.5, each with overlap 0.5.
        energy=0d0
        call compute_contact_forces()
        if (full) full_fc=fc
        if (any(fc/=full_fc)) error stop 'contact force changed'
        if (maxval(abs(fc(:,2)-kc*x(:,2)/1.5d0))>1d-12*kc) error stop 'expected four repulsive contacts'

        ! Isolate one column each of the mobility and the TEA noise transform.
        fc=0d0; fg=0d0; fs=0d0; fb=0d0
        fs(1,1)=1d0
        rand_gauss=fs
        call compute_vel()
        call BD_TEA_v2_ngb(1)
        if (.not.all(ieee_is_finite(u)).or..not.all(ieee_is_finite(noise))) error stop 'nonfinite response'
        if (any(u(2:4,1)<=0d0).or.any(noise(2:4,1)<=0d0)) error stop 'intrarod response missing'
        if (any(u(5:8,:)/=0d0).neqv.full) error stop 'wrong interrod velocity'
        if (any(noise(5:8,:)/=0d0).neqv.full) error stop 'wrong interrod noise'
        write(*,'(a,l1,a,i0,a,5es14.6)') 'interrod_hi=',full,' directed_pairs=',count(Hngb/=0), &
            ' contact_y u2x u5x noise2x noise5x=',full_fc(5,2),u(2,1),u(5,1),noise(2,1),noise(5,1)
        list_mob=Mob
        call mobility_matrix()
        if (.not.all(abs(Mob-list_mob)<1d-14)) error stop 'all-pairs and neighbor mobility differ'
    enddo
    print '(a)', 'intrarod probe PASS'
end program probe
