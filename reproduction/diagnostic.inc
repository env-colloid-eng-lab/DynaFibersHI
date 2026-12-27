! Additional observation for single-rod sampling and simultaneous virial tests.
subroutine save_one()
    implicit none
    real*8 :: p(3), r(3)
    if(nrods/=1)error stop 'diagnostic is for one rod only'
    if(counter==1)open(972,file='samples.bin',form='unformatted',access='stream',status='replace')
    r=x_rod(bprod,:)-x_rod(1,:)
    p=[r(1),r(3),r(2)]/sqrt(sum(r*r))
    write(972) (t+dt)*gamma, p, old_stress
    if(t+dt>t_end)close(972)
end subroutine save_one
