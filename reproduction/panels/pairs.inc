! Apply RPY to both elastic forces and Gaussian samples. The rod neighbour
! list is symmetric. Only the upper triangle of the bead pairs is needed.
subroutine paired_rpy()
    implicit none
    integer :: a,b,i,j,k,l,m,r,ii,ng,n3
    integer :: idx(np)
    logical :: refresh
    real*8 :: dx0,dy0,dz0,d2,d,inv,aa,bb,coef,e,aux,eps0,mu,sigma0
    real*8 :: tx,ty,tz,hx,hy,hz,ss1,ss2,ss3,ss4,ss5,ss6,s1,s2,s3,st
    real*8 :: ax,ay,az,bx,by,bz,vx,vy,vz
    real*8 :: rp(np,3),fp(np,3),wp(np,3),dv(np,3),dw(np,3),dc(np,3),ff(np,3)
    if(.not.hydrodynamic.or.BD_method/=1) error stop 'paired_rpy expects HI + TEA'
    mu=1d0/(6d0*pi)
    refresh=(counter==1.or.mod(counter,Hnbg_updt)==0)
    ff=fs+fb
    ft=ff+fc+fg
    u=mu*ft
    noise=0d0
    eps0=0d0
    if(refresh)C_TEA=0d0
    do a=1,nrods
        ! Pack this rod and its higher-index neighbors to contiguous arrays.
        m=bprod
        do j=1,bprod
            idx(j)=(a-1)*bprod+j
        enddo
        do l=1,nrods
            b=rodngb(a,l)
            if(b==0)exit
            if(b<=a)cycle
            do j=1,bprod
                idx(m+j)=(b-1)*bprod+j
            enddo
            m=m+bprod
        enddo
        do k=1,m
            j=idx(k)
            rp(k,:)=x(j,:)
            fp(k,:)=ff(j,:)
            wp(k,:)=rand_gauss(j,:)
        enddo
        dv(:m,:)=0d0
        dw(:m,:)=0d0
        if(refresh)dc(:m,:)=0d0
        do ii=1,bprod
            i=idx(ii)
            ax=x(i,1);ay=x(i,2);az=x(i,3)
            bx=ff(i,1);by=ff(i,2);bz=ff(i,3)
            vx=rand_gauss(i,1);vy=rand_gauss(i,2);vz=rand_gauss(i,3)
            ! INSERT PAIR LOOPS
        enddo
        do k=1,m
            j=idx(k)
            u(j,:)=u(j,:)+dv(k,:)
            noise(j,:)=noise(j,:)+dw(k,:)
            if(refresh)C_TEA(j,:)=C_TEA(j,:)+dc(k,:)
        enddo
    enddo
    if(refresh)then
        n3=3*np
        e=2d0*eps0/((n3*n3-n3)*mu)
        aux=(n3-1d0)*e*e-(n3-2d0)*e
        beta_TEA=(1d0-sqrt(1d0-aux))/aux
        C_TEA=1d0/sqrt(1d0+beta_TEA**2*C_TEA/mu**2)
    endif
    sigma0=sqrt(2d0*temp*dt/mu)
    noise=(mu*rand_gauss+beta_TEA*noise)*C_TEA*sigma0
end subroutine paired_rpy
