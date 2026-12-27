! Observers only. Called after the usual measure_step and before any time update.
subroutine extra_step()
    implicit none
    real*8, allocatable, save :: pair(:,:),cap(:)
    real*8, save :: sum_stress(3)=0d0, start=0d0, phase=0d0
    integer, save :: blk=1, total=0, nobs=0, events(3)=0, stride
    real*8 :: r(3), px, py, stop
    integer :: j
    logical :: cross
    if(counter==1)then
        allocate(pair(nrods,2),cap(nrods))
        cap=0d0
        pair=0d0
        open(973,file='stride.txt',status='old',action='read')
        read(973,*) stride
        close(973)
        if(stride<1)error stop 'bad observation interval'
        open(974,file='extra.tsv',status='new',action='write')
        write(974,'(a)') 'begin end samples sign_fixed net_fixed flip_fixed eta_sync N1_sync minusN2_sync'
    endif
    ! The adaptive step is a power-of-two subdivision. Sampling at the first
    ! crossing of each base-step interval avoids long-time roundoff in t.
    phase=phase+dt/t_adp
    if(phase>=stride)then
        phase=phase-stride
        do j=1,nrods
            r=x_rod(def_rods(j,2),:)-x_rod(def_rods(j,1),:)
            px=r(1)/sqrt(sum(r*r))
            py=r(3)/sqrt(sum(r*r))
            cross=(pair(j,1)*pair(j,2)<0d0.and.px*py>0d0)
            if(total>0)then
                if(cross)events(1)=events(1)+1
                if(pair(j,1)*px<0d0)events(2)=events(2)+merge(1,-1,cross)
            endif
            if(abs(px)>=0.5d0)then
                if(cap(j)*px<0d0)events(3)=events(3)+1
                cap(j)=sign(1d0,px)
            endif
            pair(j,:)=[px,py]
        enddo
        total=total+1
        nobs=nobs+1
    endif
    sum_stress=sum_stress+stress_before*gamma*dt
    stop=(t+dt)*gamma
    if(stop>=blk*5d0.or.t+dt>t_end)then
        write(974,'(2(es23.15,1x),4(i10,1x),3(es23.15,1x))') start,stop,nobs,events,sum_stress/(stop-start)
        flush(974)
        sum_stress=0d0
        start=stop
        blk=blk+1
        nobs=0
        events=0
    endif
end subroutine extra_step
