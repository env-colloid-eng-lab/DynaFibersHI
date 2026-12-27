! Same ordered RPY entries as mobility_matrix_ngb, vectorized by neighbor slot.
subroutine mobility_matrix_ngb()
    implicit none
    integer :: i,j,k,m
    real*8 :: rx,ry,rz,shift,d,u2,aa,bb,denom
    real*8 :: ar(np),br(np),cr(np),dist(np)
    real*8 :: rr11,rr22,rr33,rr12,rr13,rr23
    do i=1,np
        Mob(i,1,:,:)=idt/(6d0*pi)
        m=0
        do while(Hngb(i,m+1)/=0)
            m=m+1
        enddo
        ! Use anint as in periodic_mod::calc_r_p (sheared minimum image).
        !$omp simd private(j,rx,ry,rz,shift)
        do k=1,m
            j=Hngb(i,k)
            rx=x(i,1)-x(j,1)
            ry=x(i,2)-x(j,2)
            rz=x(i,3)-x(j,3)
            shift=anint(rz/Lz)
            rx=rx-shift*strain*Lz
            rx=rx-anint(rx/Lx)*Lx
            ry=ry-anint(ry/Ly)*Ly
            rz=rz-shift*Lz
            ar(k)=rx; br(k)=ry; cr(k)=rz
            dist(k)=sqrt(rx**2+ry**2+rz**2)
        enddo
        !$omp end simd
        !$omp simd private(rx,ry,rz,d,u2,aa,bb,denom,rr11,rr22,rr33,rr12,rr13,rr23)
        do k=1,m
            rx=ar(k);ry=br(k);rz=cr(k)
            d=dist(k)
            u2=d**2
            rr11=(rx*rx)/u2; rr22=(ry*ry)/u2; rr33=(rz*rz)/u2
            rr12=(rx*ry)/u2; rr13=(rx*rz)/u2; rr23=(ry*rz)/u2
            if(d>2d0)then
                aa=1d0+2d0/(3d0*u2)
                bb=1d0-2d0/u2
                denom=8d0*pi*d
            else
                aa=1d0-9d0*d/32d0
                bb=3d0*d/32d0
                denom=6d0*pi
            endif
            Mob(i,k+1,1,1)=(aa+bb*rr11)/denom
            Mob(i,k+1,2,2)=(aa+bb*rr22)/denom
            Mob(i,k+1,3,3)=(aa+bb*rr33)/denom
            Mob(i,k+1,1,2)=(bb*rr12)/denom
            Mob(i,k+1,1,3)=(bb*rr13)/denom
            Mob(i,k+1,2,3)=(bb*rr23)/denom
            Mob(i,k+1,2,1)=Mob(i,k+1,1,2)
            Mob(i,k+1,3,1)=Mob(i,k+1,1,3)
            Mob(i,k+1,3,2)=Mob(i,k+1,2,3)
        enddo
        !$omp end simd
    enddo
end subroutine mobility_matrix_ngb
