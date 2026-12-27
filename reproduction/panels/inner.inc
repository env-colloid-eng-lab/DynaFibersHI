            ss1=0d0;ss2=0d0;ss3=0d0;ss4=0d0;ss5=0d0;ss6=0d0
            s1=0d0;s2=0d0;s3=0d0;st=0d0
            !$omp simd private(dx0,dy0,dz0,d2,d,inv,aa,bb,coef,tx,ty,tz,hx,hy,hz) &
            !$omp& reduction(+:ss1,ss2,ss3,ss4,ss5,ss6,s1,s2,s3,st)
            do k=ii+1,m
                dx0=ax-rp(k,1)
                dy0=ay-rp(k,2)
                dz0=az-rp(k,3)
                ! Periodic minimum image, with Lees-Edwards shift before wrapping x.
                coef=sign(aint(abs(dz0)*(1d0/Lz)+0.5d0),dz0)
                dz0=dz0-coef*Lz
                dx0=dx0-coef*strain*Lz
                dx0=dx0-sign(aint(abs(dx0)*(1d0/Lx)+0.5d0),dx0)*Lx
                dy0=dy0-sign(aint(abs(dy0)*(1d0/Ly)+0.5d0),dy0)*Ly
                d2=dx0*dx0+dy0*dy0+dz0*dz0
                d=sqrt(d2)
                inv=1d0/d
                ! M = aa I + bb r r^T, for non-overlapping and overlapping beads.
                coef=inv*inv
                aa=merge((1d0+2d0/3d0*coef)*inv/(8d0*pi),mu*(1d0-9d0*d/32d0),d>2d0)
                bb=merge((1d0-2d0*coef)*inv/(8d0*pi),mu*3d0*d/32d0,d>2d0)*coef
                tx=bb*(dx0*bx+dy0*by+dz0*bz)
                ty=bb*(dx0*vx+dy0*vy+dz0*vz)
                hx=bb*(dx0*fp(k,1)+dy0*fp(k,2)+dz0*fp(k,3))
                hy=bb*(dx0*wp(k,1)+dy0*wp(k,2)+dz0*wp(k,3))
                dv(k,1)=dv(k,1)+(aa*bx+dx0*tx)
                dv(k,2)=dv(k,2)+(aa*by+dy0*tx)
                dv(k,3)=dv(k,3)+(aa*bz+dz0*tx)
                dw(k,1)=dw(k,1)+(aa*vx+dx0*ty)
                dw(k,2)=dw(k,2)+(aa*vy+dy0*ty)
                dw(k,3)=dw(k,3)+(aa*vz+dz0*ty)
                ss1=ss1+(aa*fp(k,1)+dx0*hx)
                ss2=ss2+(aa*fp(k,2)+dy0*hx)
                ss3=ss3+(aa*fp(k,3)+dz0*hx)
                ss4=ss4+(aa*wp(k,1)+dx0*hy)
                ss5=ss5+(aa*wp(k,2)+dy0*hy)
                ss6=ss6+(aa*wp(k,3)+dz0*hy)
                ! BEGIN TEA
                coef=bb*(2d0*aa+bb*d2)
                tx=aa*aa+coef*dx0*dx0
                ty=aa*aa+coef*dy0*dy0
                tz=aa*aa+coef*dz0*dz0
                dc(k,1)=dc(k,1)+tx
                dc(k,2)=dc(k,2)+ty
                dc(k,3)=dc(k,3)+tz
                s1=s1+tx;s2=s2+ty;s3=s3+tz
                st=st+(3d0*aa+bb*(dx0+dy0+dz0)**2)
                ! END TEA
            enddo
            !$omp end simd
            u(i,:)=u(i,:)+[ss1,ss2,ss3]
            noise(i,:)=noise(i,:)+[ss4,ss5,ss6]
            ! BEGIN TEA
            C_TEA(i,:)=C_TEA(i,:)+[s1,s2,s3]
            eps0=eps0+st
            ! END TEA
