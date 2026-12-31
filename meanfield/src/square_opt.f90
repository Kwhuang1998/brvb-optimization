module square_opt
  use square_wick
  implicit none
contains
  subroutine bfgs(g,fam,j2,j3,x,rho,exact,opt,res)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(in)::j2,j3,rho
    real(dp),intent(inout)::x(nv)
    logical,intent(in)::exact
    type(settings_t),intent(in)::opt
    type(result_t),intent(out)::res
    real(dp)::lo(nv),hi(nv),grad(nv),gt(nv),pg(nv),p(nv),xt(nv),s(nv),y(nv),hy(nv)
    real(dp)::hinv(nv,nv),eye(nv,nv),alpha,slope,sy,yhy,pgn,stepmax
    logical::active(nv),ok,accepted
    type(obs_t)::o,ot
    real(dp)::aa(nb),bb(nb),daa(nb,nv),dbb(nb,nv)
    integer::it,ls,i,j,reset
    call canonical_x(fam,x,opt)
    call bounds(fam,opt,lo,hi,active,exact)
    eye=0;do i=1,nv;eye(i,i)=1;end do
    hinv=eye
    if(.not.exact)hinv(7,7)=1/max(1.0_dp,rho)
    call evaluate(g,fam,x,j2,j3,rho,exact,o,grad,ok)
    res=result_t();res%neval=1
    if(.not.ok)then;res%x=x;return;end if
    do it=1,opt%maxiter
      call projected_gradient(x,grad,lo,hi,active,pg)
      pgn=maxval(abs(pg))
      if(pgn<opt%gtol)exit
      p=-matmul(hinv,pg)
      do i=1,nv
        if(.not.active(i))p(i)=0
        if(x(i)<=lo(i)+1.e-11_dp.and.p(i)<0)p(i)=0
        if(x(i)>=hi(i)-1.e-11_dp.and.p(i)>0)p(i)=0
      end do
      if(dot_product(grad,p)>= -1.e-12_dp*dot_product(pg,pg))then
        p=-pg;hinv=eye
      end if
      ! Limit giant steps without changing their direction.
      stepmax=maxval(abs(p(1:6)))
      if(stepmax>0.75_dp)p=p*(0.75_dp/stepmax)
      if(abs(p(7))>3)p=p*(3/abs(p(7)))
      accepted=.false.
      do reset=0,1
        alpha=1
        do ls=1,36
          xt=max(lo,min(hi,x+alpha*p))
          s=xt-x;s(7)=merge(0.0_dp,s(7),exact)
          slope=dot_product(grad,s)
          if(slope>=0)then;alpha=alpha/2;cycle;end if
          call evaluate(g,fam,xt,j2,j3,rho,exact,ot,gt,ok);res%neval=res%neval+1
          if(ok)then
            if(ot%objective<=o%objective+1.e-4_dp*slope)then;accepted=.true.;exit;end if
          end if
          alpha=alpha/2
        end do
        if(accepted)exit
        p=-pg;hinv=eye
        stepmax=max(1.0_dp,maxval(abs(p(1:6)))/0.30_dp,abs(p(7))/2)
        p=p/stepmax
      end do
      if(.not.accepted)exit
      s=xt-x;y=gt-grad
      where(.not.active)s=0
      where(.not.active)y=0
      sy=dot_product(s,y)
      if(sy>1.e-12_dp*sqrt(max(0.0_dp,dot_product(s,s)*dot_product(y,y))).and.sy>1.e-24_dp)then
        hy=matmul(hinv,y);yhy=dot_product(y,hy)
        do j=1,nv
          do i=1,nv
            hinv(i,j)=hinv(i,j)+(1+yhy/sy)*s(i)*s(j)/sy-(s(i)*hy(j)+hy(i)*s(j))/sy
          end do
        end do
      else
        hinv=eye
        if(.not.exact)hinv(7,7)=1/max(1.0_dp,rho)
      end if
      x=xt;o=ot;grad=gt
    end do
    call projected_gradient(x,grad,lo,hi,active,pg)
    res%x=x;res%o=o;res%pg=maxval(abs(pg));res%iterations=min(it,opt%maxiter)
    res%status=0
    if(res%pg>=opt%gtol)res%status=1
    if(abs(o%number-1)>opt%number_tol)res%status=2
    call build_ansatz(fam,x,aa,bb,daa,dbb)
    do i=1,5
      if(.not.active(i))cycle
      if(sum(daa(:,i)**2+dbb(:,i)**2)<1.e-12_dp)cycle
      if(x(i)>=hi(i)-1.e-5_dp.or.(opt%signed_amplitudes.and.x(i)<=lo(i)+1.e-5_dp))res%wall=1
    end do
    if(res%wall==1)res%status=3
  end subroutine
  subroutine polish(g,fam,j2,j3,x,opt,res,full_ladder)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(in)::j2,j3
    real(dp),intent(inout)::x(nv)
    type(settings_t),intent(in)::opt
    type(result_t),intent(out)::res
    logical,intent(in)::full_ladder
    type(result_t)::r,pen
    logical::ok
    integer::i,first,neval,its
    call canonical_x(fam,x,opt)
    call repair_number(g,fam,x,ok)
    res=result_t()
    if(.not.ok)return
    neval=0;its=0;first=opt%nr
    if(full_ladder)first=1
    do i=first,opt%nr
      call bfgs(g,fam,j2,j3,x,opt%rho(i),.false.,opt,r)
      neval=neval+r%neval;its=its+r%iterations
    end do
    pen=r
    if(opt%exact_polish)then
      call bfgs(g,fam,j2,j3,x,0.0_dp,.true.,opt,r)
      neval=neval+r%neval;its=its+r%iterations
    end if
    res=r;res%neval=neval;res%iterations=its
    res%penalty_stage_e=pen%o%e;res%penalty_stage_n=pen%o%number
    res%penalty_stage_f=pen%o%objective;res%penalty_stage_pg=pen%pg;res%rho_final=opt%rho(opt%nr)
  end subroutine
  subroutine anneal(g,fam,j2,j3,x,opt,rng,res)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(in)::j2,j3
    real(dp),intent(inout)::x(nv)
    type(settings_t),intent(in)::opt
    type(rng_t),intent(inout)::rng
    type(result_t),intent(out)::res
    real(dp)::trial(nv),bestx(nv),lo(nv),hi(nv),grad(nv),temp,width,u,target,scale
    type(obs_t)::o,ot,best
    logical::active(nv),ok
    integer::it,j,accepted,attempted,retry
    call canonical_x(fam,x,opt)
    call bounds(fam,opt,lo,hi,active,.false.)
    call repair_number(g,fam,x,ok)
    ! A hopping-dominated seed can hit a Delta=0 edge without enough squeezing.
    ! Retry with reduced hopping rather than wasting an entire independent chain.
    do retry=1,16
      if(ok)exit
      x(3:5)=0.5_dp*x(3:5)
      if(fam==4.and.x(6)<1.e-4_dp)x(6)=0.6_dp
      call repair_number(g,fam,x,ok)
    end do
    res=result_t()
    if(.not.ok)return
    call evaluate(g,fam,x,j2,j3,opt%rho(1),.false.,o,grad,ok,calculate_gradient=.false.)
    if(.not.ok)return
    best=o;bestx=x;width=opt%sa_step;accepted=0;attempted=0
    do it=1,opt%sa_steps
      temp=opt%sa_t0*(opt%sa_tf/opt%sa_t0)**(real(it-1,dp)/max(1,opt%sa_steps-1))
      trial=x
      do j=1,6
        if(.not.active(j))cycle
        scale=1
        if(j==6)scale=0.25_dp
        trial(j)=trial(j)+width*scale*gaussian(rng)
        ! Reflect at bounds; exact boundary seeds are also tested separately.
        trial(j)=lo(j)+modulo(trial(j)-lo(j),2*(hi(j)-lo(j)))
        if(trial(j)>hi(j))trial(j)=2*hi(j)-trial(j)
      end do
      ! Number-aware proposal, NOT hard number enforcement in the penalty stage:
      ! propose n close to 1 on the natural sqrt(T/rho) scale, invert only lambda.
      target=o%number+0.30_dp*sqrt(temp/opt%rho(1))*gaussian(rng)
      if(target<0.05_dp)target=0.10_dp-target
      call repair_number(g,fam,trial,ok,target)
      attempted=attempted+1
      if(ok)then
        call evaluate(g,fam,trial,j2,j3,opt%rho(1),.false.,ot,grad,ok,calculate_gradient=.false.)
        if(ok)then
          if(ot%objective<best%objective)then;best=ot;bestx=trial;end if
          u=uniform(rng)
          if(ot%objective-o%objective<= -temp*log(u))then
            x=trial;o=ot;accepted=accepted+1
          end if
        end if
      end if
      if(mod(it,60)==0)then
        if(real(accepted,dp)/max(1,attempted)>0.50_dp)width=min(1.5_dp,1.20_dp*width)
        if(real(accepted,dp)/max(1,attempted)<0.20_dp)width=max(0.015_dp,0.80_dp*width)
        accepted=0;attempted=0
      end if
    end do
    x=bestx
    call polish(g,fam,j2,j3,x,opt,res,.true.)
    res%neval=res%neval+opt%sa_steps+1
  end subroutine
end module
