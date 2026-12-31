module square_wick
  use square_base
  implicit none
contains
  subroutine fields(g,fam,x,d,beta,edge,idx,a,b,da,db)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(in)::x(nv)
    real(dp),intent(out)::d(g%nk),beta(g%nk),edge,a(nb),b(nb),da(nb,nv),db(nb,nv)
    integer,intent(out)::idx
    integer::k
    call build_ansatz(fam,x,a,b,da,db)
    do k=1,g%nk
      d(k)=2*dot_product(a,g%sn(:,k))
      beta(k)=2*dot_product(b,g%cs(:,k))
    end do
    idx=maxloc(abs(d)-beta,dim=1);edge=abs(d(idx))-beta(idx)
  end subroutine
  ! Solve n(ell)=target; this is ONLY a scalar coordinate/feasibility solve, not
  ! an A/B self-consistency iteration. h is formed without lambda-edge cancellation.
  subroutine solve_number(d,beta,edge,ell,target,ok)
    real(dp),intent(in)::d(:),beta(:),edge,target
    real(dp),intent(inout)::ell
    logical,intent(out)::ok
    real(dp)::lo,hi,t,n,dn,eta,h,xi,w,base(size(d)),trial
    integer::it,k,Nk
    nk=size(d);base=max(0.0_dp,edge-(abs(d)-beta))
    lo=-40;hi=8;t=max(lo,min(hi,ell));ok=.false.
    if(maxval(abs(d))<1.e-14_dp.or.target<=0)return
    do it=1,100
      eta=exp(t);n=0;dn=0
      do k=1,nk
        h=base(k)+eta;xi=abs(d(k))+h;w=sqrt(h*(2*abs(d(k))+h))
        ! xi/w - 1 in cancellation-free form.
        n=n+d(k)**2/(w*(xi+w))
        dn=dn-d(k)**2*eta/(w*w*w)
      end do
      n=n/nk;dn=dn/nk
      if(abs(n-target)<2.e-12_dp)then;ok=.true.;exit;end if
      if(n>target)then;lo=t;else;hi=t;end if
      if(dn< -1.e-30_dp)then;trial=t-(n-target)/dn;else;trial=0.5_dp*(lo+hi);end if
      if(trial<=lo.or.trial>=hi.or..not.ieee_is_finite(trial))trial=0.5_dp*(lo+hi)
      t=trial
    end do
    ell=t
  end subroutine
  subroutine repair_number(g,fam,x,ok,target)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(inout)::x(nv)
    logical,intent(out)::ok
    real(dp),optional,intent(in)::target
    real(dp)::d(g%nk),bt(g%nk),edge,a(nb),b(nb),da(nb,nv),db(nb,nv),nt
    integer::idx
    nt=1;if(present(target))nt=target
    call fields(g,fam,x,d,bt,edge,idx,a,b,da,db)
    call solve_number(d,bt,edge,x(7),nt,ok)
  end subroutine
  subroutine evaluate(g,fam,x,j2,j3,rho,exact,o,grad,ok,number_grad,energy_grad,calculate_gradient)
    type(mesh_t),intent(in)::g
    integer,intent(in)::fam
    real(dp),intent(inout)::x(nv)
    real(dp),intent(in)::j2,j3,rho
    logical,intent(in)::exact
    type(obs_t),intent(out)::o
    real(dp),intent(out)::grad(nv)
    logical,intent(out)::ok
    real(dp),optional,intent(out)::number_grad(nv),energy_grad(nv)
    logical,optional,intent(in)::calculate_gradient
    logical::dograd
    real(dp)::d(g%nk),bt(g%nk),a(nb),b(nb),da(nb,nv),db(nb,nv),edge
    real(dp)::dedge(nv),dd(nv),dbt(nv),dh(nv),response(nv),gn(nv),ge(nv)
    real(dp)::ga(nb,nv),gb(nb,nv),eta,h,xi,w,base,v,t,sgn,weights(nb),softtol
    integer::k,j,idx,mingap_idx
    o=obs_t();grad=0;ok=.false.
    dograd=.true.;if(present(calculate_gradient))dograd=calculate_gradient
    if(exact)dograd=.true.
    call fields(g,fam,x,d,bt,edge,idx,a,b,da,db)
    if(exact)then
      call solve_number(d,bt,edge,x(7),1.0_dp,ok)
      if(.not.ok)return
    end if
    eta=exp(x(7));o%lambda=edge+eta;o%edge=edge;o%eta=eta
    o%scale=sqrt(o%lambda**2+4*sum(a*a+b*b))
    do j=1,nv
      dedge(j)=sign(1.0_dp,d(idx))*2*dot_product(da(:,j),g%sn(:,idx)) &
                -2*dot_product(db(:,j),g%cs(:,idx))
    end do
    ga=0;gb=0;gn=0;o%number=0;o%abar=0;o%bbar=0;o%gap=big;o%nsoft=0;o%soft_count=0
    softtol=2.e-10_dp*max(1.0_dp,maxval(abs(d)),maxval(abs(bt)))
    mingap_idx=idx
    do k=1,g%nk
      base=edge-(abs(d(k))-bt(k))
      if(base< -1.e-10_dp) return
      base=max(0.0_dp,base);h=base+eta;xi=abs(d(k))+h
      w=sqrt(h*(2*abs(d(k))+h))
      if(.not.ieee_is_finite(w).or.w<=0)return
      v=d(k)**2/(w*(xi+w));t=d(k)/w
      o%number=o%number+v
      o%abar=o%abar+0.5_dp*g%sn(:,k)*t
      o%bbar=o%bbar+0.5_dp*g%cs(:,k)*v
      if(w<o%gap)then;o%gap=w;mingap_idx=k;end if
      if(base<=softtol)then
        o%nsoft=o%nsoft+v;o%soft_count=o%soft_count+1
      end if
      if(.not.dograd)cycle
      sgn=sign(1.0_dp,d(k))
      do j=1,nv
        dd(j)=2*dot_product(da(:,j),g%sn(:,k));dbt(j)=2*dot_product(db(:,j),g%cs(:,k))
      end do
      dh=dedge+dbt-sgn*dd;dh(7)=dh(7)+eta
      ! xi*dDelta-Delta*dxi = h*dDelta-Delta*dh, stable near the soft mode.
      response=(h*dd-d(k)*dh)/(w*w*w)
      gn=gn+d(k)*response
      do j=1,nv
        ga(:,j)=ga(:,j)+0.5_dp*g%sn(:,k)*xi*response(j)
        gb(:,j)=gb(:,j)+0.5_dp*g%cs(:,k)*d(k)*response(j)
      end do
    end do
    o%number=o%number/g%nk;o%abar=o%abar/g%nk;o%bbar=o%bbar/g%nk;o%nsoft=o%nsoft/g%nk
    ga=ga/g%nk;gb=gb/g%nk;gn=gn/g%nk
    weights=[1.0_dp,1.0_dp,j2,j2,j3,j3]
    o%e=1.5_dp*sum(weights*(o%bbar**2-o%abar**2))
    do j=1,nv
      ge(j)=3*sum(weights*(o%bbar*gb(:,j)-o%abar*ga(:,j)))
    end do
    o%penalty=rho*(o%number-1)**2;o%objective=o%e+o%penalty
    grad=ge+2*rho*(o%number-1)*gn
    if(exact)then
      if(abs(gn(7))<1.e-25_dp)return
      ! Implicit differentiation of n(theta,ell(theta))=1.
      grad=ge-(ge(7)/gn(7))*gn;grad(7)=0
      o%objective=o%e;o%penalty=0
    end if
    o%gap_scaled=o%gap/o%scale
    o%kx=g%kx(mingap_idx);o%ky=g%ky(mingap_idx)
    if(present(number_grad))number_grad=gn
    if(present(energy_grad))energy_grad=ge
    ok=ieee_is_finite(o%e).and.all(ieee_is_finite(grad))
  end subroutine
  ! Independent recursive Wick calculation in the style of tri.f90.
  ! Uses zero-mean SU(2)-singlet Gaussian covariances on a single physical bond.
  recursive function wick_recursive(ops,used,cov) result(val)
    integer,intent(in)::ops(3,4) ! (creation=1/annihilation=2, spin, site)
    logical,intent(in)::used(4)
    real(dp),intent(in)::cov(2,2,2,2,2,2)
    real(dp)::val,f
    logical::next(4)
    integer::i,j
    val=0;i=0
    do j=1,4
      if(.not.used(j))then;i=j;exit;end if
    end do
    if(i==0)then;val=1;return;end if
    do j=i+1,4
      if(used(j))cycle
      f=cov(ops(1,i),ops(2,i),ops(3,i),ops(1,j),ops(2,j),ops(3,j))
      next=used;next(i)=.true.;next(j)=.true.
      val=val+f*wick_recursive(ops,next,cov)
    end do
  end function
  function bond_energy_recursive(aa,bb,number) result(e)
    real(dp),intent(in)::aa,bb,number
    real(dp)::e,cov(2,2,2,2,2,2),norm,an,zsgn
    integer::i,j,s,t,ops(3,4)
    logical::used(4)
    cov=0;used=.false.
    do i=1,2
      do j=1,2
        do s=1,2
          do t=1,2
            norm=0;an=0
            if(s==t)then
              norm=bb;if(i==j)norm=number/2
            end if
            if(i/=j.and.s/=t)then
              an=aa
              if(i==2)an=-an
              if(s==2)an=-an
            end if
            cov(1,s,i,2,t,j)=norm;cov(2,s,i,1,t,j)=norm
            if(i==j.and.s==t)cov(2,s,i,1,t,j)=norm+1
            cov(2,s,i,2,t,j)=an;cov(1,s,i,1,t,j)=an
          end do
        end do
      end do
    end do
    ops(1,:)=[1,2,1,2];ops(3,:)=[1,1,2,2];e=0
    do s=1,2
      do t=1,2
        ops(2,:)=[s,s,t,t];zsgn=real((3-2*s)*(3-2*t),dp)
        e=e+0.25_dp*zsgn*wick_recursive(ops,used,cov)
      end do
    end do
    ops(2,:)=[1,2,2,1];e=e+0.5_dp*wick_recursive(ops,used,cov)
    ops(2,:)=[2,1,1,2];e=e+0.5_dp*wick_recursive(ops,used,cov)
  end function
end module
