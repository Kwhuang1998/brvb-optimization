module rvb_sampling
  use bvmc_precision, only: dp
  use rvb_amplitude, only: evaluate_amplitude
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: initialize_chain, exchange_steps, statistical_inefficiency
contains
  subroutine initialize_chain(spin,a,seed,logamp,phase,ok)
    integer,intent(inout)::spin(:)
    real(dp),intent(in)::a(:,:)
    integer,intent(in)::seed
    real(dp),intent(out)::logamp,phase
    logical,intent(out)::ok
    integer::ns,i,j,k,t,tmp
    integer,allocatable::rng(:)
    real(dp)::u,c
    call random_seed(size=ns);allocate(rng(ns))
    do i=1,ns
      rng(i)=modulo(seed,10000000)+7919*i
    end do
    call random_seed(put=rng)
    ! A supplied/restarted configuration is tried before random initialization.
    if(all(abs(spin)==1).and.sum(spin)==0)then
      call evaluate_amplitude(spin,a,logamp,phase,c,ok)
      if(.not.ok)return
      if(phase/=0)return
    end if
    do t=1,10000
      spin=-1;spin(1:size(spin)/2)=1
      do k=size(spin),2,-1
        call random_number(u);j=1+int(u*k)
        tmp=spin(j);spin(j)=spin(k);spin(k)=tmp
      end do
      call evaluate_amplitude(spin,a,logamp,phase,c,ok)
      if(.not.ok)return
      if(phase/=0)return
    end do
    ok=.false.
  end subroutine

  subroutine exchange_steps(spin,a,logamp,phase,nsteps,accepted,attempted,ok)
    integer,intent(inout)::spin(:)
    real(dp),intent(in)::a(:,:)
    real(dp),intent(inout)::logamp,phase
    integer,intent(in)::nsteps
    integer,intent(out)::accepted,attempted
    logical,intent(out)::ok
    integer::k,i,j,n
    integer::trial(size(spin)),up(size(spin)/2),dn(size(spin)/2)
    real(dp)::u,v,lt,pt,cond
    n=size(spin)/2;accepted=0;attempted=0;ok=.true.
    do k=1,nsteps
      up=pack([(i,i=1,size(spin))],spin==1)
      dn=pack([(i,i=1,size(spin))],spin==-1)
      call random_number(u);call random_number(v)
      i=up(1+int(n*u));j=dn(1+int(n*v))
      trial=spin;trial(i)=-trial(i);trial(j)=-trial(j)
      call evaluate_amplitude(trial,a,lt,pt,cond,ok)
      if(.not.ok)return ! Numerical failure is fatal, never a rejected sample.
      attempted=attempted+1
      if(pt==0)cycle ! Only an independently certified node is rejected here.
      call random_number(u)
      if(log(max(tiny(1.0_dp),u))<min(0.0_dp,2*(lt-logamp)))then
        spin=trial;logamp=lt;phase=pt;accepted=accepted+1
      end if
    end do
  end subroutine

  function statistical_inefficiency(x) result(tau)
    real(dp),intent(in)::x(:)
    real(dp)::tau,mean,var,c1,c2
    integer::n,k
    n=size(x);tau=1
    if(n<8)return
    ! An exactly constant observable has no estimable autocorrelation; ignore
    ! only roundoff-scale variation, not small physical fluctuations.
    if(maxval(x)-minval(x)<=64*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(x))))return
    mean=sum(x)/n;var=sum((x-mean)**2)/n
    if(var<=tiny(1.0_dp))return
    ! Initial positive pairs, bounded by half of each individual chain.
    do k=1,n/2-1,2
      c1=sum((x(1:n-k)-mean)*(x(k+1:n)-mean))/(n-k)/var
      c2=sum((x(1:n-k-1)-mean)*(x(k+2:n)-mean))/(n-k-1)/var
      if(c1+c2<=0)exit
      tau=tau+2*(c1+c2)
    end do
    tau=max(1.0_dp,min(real(n,dp),tau))
  end function
end module
