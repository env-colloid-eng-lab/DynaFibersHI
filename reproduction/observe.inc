! Observation only, called after positions were advanced. x,y,z here are
! the axes of the manuscript (x,z,y of the program).
subroutine measure_step()
    use, intrinsic :: ieee_arithmetic
    implicit none
    real*8, allocatable, save :: prev(:,:),state(:)
    real*8, save :: cum(12)=0d0, start=0d0
    integer, save :: block=1, nstep=0, nadapt=0, ev(4)=0
    real*8 :: p(3),r(3),q(6),d,h,stop
    integer :: j
    if(counter==1)then
        allocate(prev(nrods,3),state(nrods))
        state=0d0
        open(971,file='blocks.tsv',status='replace',action='write')
        write(971,"(a)") "begin end steps adaptive sign px_forward px_any flip Qxx Qyy Qzz Qxy Qxz Qyz "//&
            "eta_xy eta_yx N1 minusN2 cont_xy length"
    endif
    q=0d0
    h=0d0
    do j=1,nrods
        r=x_rod(def_rods(j,2),:)-x_rod(def_rods(j,1),:)
        d=sqrt(sum(r*r))
        if (.not.ieee_is_finite(d) .or. d<1d-9 .or. d>30d0) error stop 'invalid rod length'
        h=h+d
        p=[r(1),r(3),r(2)]/d
        q=q+[p(1)**2,p(2)**2,p(3)**2,p(1)*p(2),p(1)*p(3),p(2)*p(3)]
        if(counter>1)then
            if(prev(j,1)*prev(j,2)<0d0 .and. p(1)*p(2)>0d0)then
                ev(1)=ev(1)+1
                if(prev(j,1)*p(1)<0d0)ev(2)=ev(2)+1
            endif
            if(prev(j,1)*p(1)<0d0)ev(3)=ev(3)+1
        endif
        ! Independent diagnostic: complete reversal between opposite caps.
        if(abs(p(1))>=0.5d0)then
            if(state(j)*p(1)<0d0)ev(4)=ev(4)+1
            state(j)=sign(1d0,p(1))
        endif
        prev(j,:)=p
    enddo
    call comp_stress()
    cum(1:6)=cum(1:6)+q*(gamma*dt/nrods)
    cum(7:12)=cum(7:12)+dt*[Sigma(1,3),Sigma(3,1),gamma*(Sigma(1,1)-Sigma(3,3)), &
                gamma*(Sigma(2,2)-Sigma(3,3)),Sigma_b(1,3),gamma*h/nrods]
    nstep=nstep+1
    if(dt<t_adp)nadapt=nadapt+1
    stop=(t+dt)*gamma
    if(stop>=block*5d0 .or. t+dt>t_end)then
        write(971,'(2(es23.15,1x),6(i10,1x),12(es23.15,1x))') start,stop,nstep,nadapt,ev,cum/(stop-start)
        flush(971)
        cum=0d0; nstep=0; nadapt=0; ev=0; start=stop; block=block+1
    endif
end subroutine measure_step
