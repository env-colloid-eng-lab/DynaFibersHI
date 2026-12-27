    block
        use, intrinsic :: ieee_arithmetic
        real*8 :: ur(np,3),wr(np,3),cr(np,3),br,err(4)
        real*8,save :: worst(4)=0d0
        ur=u;wr=noise;cr=C_TEA;br=beta_TEA
        call paired_rpy()
        if(.not.(all(ieee_is_finite(u)).and.all(ieee_is_finite(ur)).and. &
            all(ieee_is_finite(noise)).and.all(ieee_is_finite(wr)).and. &
            all(ieee_is_finite(C_TEA)).and.all(ieee_is_finite(cr)).and. &
            ieee_is_finite(br).and.ieee_is_finite(beta_TEA))) error stop 'non-finite HI comparison'
        err(1)=maxval(abs(ur-u))/max(maxval(abs(ur)),1d-20)
        err(2)=maxval(abs(wr-noise))/max(maxval(abs(wr)),1d-20)
        err(3)=maxval(abs(cr-C_TEA))
        err(4)=abs(br-beta_TEA)
        if(.not.all(err<2d-10))then
            write(*,*)counter,err
            error stop 'RPY comparison failed'
        endif
        worst=max(worst,err)
        if(mod(counter,100)==0.or.t+dt>t_end)write(*,*) 'maxerrors', counter, worst
        u=ur;noise=wr;C_TEA=cr;beta_TEA=br
    end block
