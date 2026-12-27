! Record signed crossings separately from completed end reversals.
subroutine collect_panel(j,p,old,cap)
    implicit none
    integer, intent(in) :: j
    real*8, intent(in) :: p(3),old(3),cap
    real*8, save :: spacing,next_save
    real*8, allocatable, save :: last_cross(:)
    real*8 :: now
    if(counter==1.and.j==1)then
        open(983,file='spacing.txt',action='read',status='old')
        read(983,*) spacing
        close(983)
        open(984,file='directions.f32',access='stream',form='unformatted',action='write',status='new')
        open(985,file='events.tsv',action='write',status='new')
        write(985,'(a)') 'strain rod type last_cross px py pz'
        next_save=spacing
        allocate(last_cross(nrods))
        last_cross=-1d0
    endif
    now=(t+dt)*gamma
    if(now>=next_save)then
        write(984)real(p,kind=4)
        if(j==nrods)next_save=next_save+spacing
    endif
    if(counter>1)then
        if(old(1)*p(1)<0d0)then
            last_cross(j)=now
            write(985,'(es23.15,1x,i5,1x,i3,1x,es23.15,3(1x,es16.8))') &
              now,j,merge(1,-1,old(1)*old(2)<0d0.and.p(1)*p(2)>0d0),now,p
        endif
        if(abs(p(1))>=0.5d0.and.cap*p(1)<0d0)then
            write(985,'(es23.15,1x,i5,1x,i3,1x,es23.15,3(1x,es16.8))') now,j,2,last_cross(j),p
        endif
    endif
end subroutine collect_panel
