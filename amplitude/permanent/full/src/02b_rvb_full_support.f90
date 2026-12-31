module rvb_full_support
  ! Numerators for importance sampling with any strictly positive q(x).
  ! No expression divides by Psi(x), including at an exact node.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use bvmc_precision, only: dp
  use bvmc_model_mod, only: square_model_t
  use rvb_amplitude, only: evaluate_amplitude,evaluate_scaled_amplitude
  use rvb_exchange_sum, only: exchange_hamiltonian_sums
  use rvb_timing, only: timing_start,timing_end,pt_gradient,pt_eloc
  implicit none
  private
  public :: weighted_raw_observables
  logical, public :: use_batched_exchange=.true.
  ! Production-style default in this local trial: every energy component uses
  ! the exact batch polynomial. Invalid/nonfinite values propagate as errors;
  ! they do not switch algorithms or discard the sampled configuration.
  logical, public :: allow_exchange_fallback=.false.
contains
  subroutine weighted_raw_observables(model,a,spin,logq,v,d,hparts,ok,need_gradient,failure_stage)
    type(square_model_t),intent(in)::model
    real(dp),intent(in)::a(:,:),logq
    integer,intent(in)::spin(:)
    real(dp),intent(out)::v,d(:),hparts(3)
    logical,intent(out)::ok
    logical,optional,intent(in)::need_gradient
    character(*),optional,intent(out)::failure_stage
    real(dp)::profile_stamp(2)
    real(dp)::p,ds(size(d)),logscale,logabs,phase,condition,diagonal,coupling,swap_value
    real(dp)::swap_cache(size(spin),size(spin))
    real(dp)::sw(3),sw_logscale,weighted_sw(3)
    logical::with_gradient,seen(size(spin),size(spin)),good,reliable(3)
    integer::i,j,b,c,k,lo,hi,exchanged(size(spin))
    v=0;d=0;hparts=0;ok=.false.;seen=.false.;swap_cache=0
    if(present(failure_stage))failure_stage="shape/logq"
    if(size(spin)/=model%nsite.or.size(d)/=model%nsite*(model%nsite-1)/2)return
    if(.not.ieee_is_finite(logq))return
    with_gradient=.true.;if(present(need_gradient))with_gradient=need_gradient
    if(with_gradient)then
      if(present(failure_stage))failure_stage="current amplitude/gradient"
      call timing_start(profile_stamp)
      call evaluate_scaled_amplitude(spin,a,p,ds,logscale,condition,good)
      call timing_end(pt_gradient,profile_stamp)
      if(.not.good)return
      if(present(failure_stage))failure_stage="weighted amplitude scaling"
      call multiply_exp(p,logscale-.5_dp*logq,v,good)
      if(.not.good)return
      do k=1,size(d)
        call multiply_exp(ds(k),logscale-.5_dp*logq,d(k),good)
        if(.not.good)then
          if(present(failure_stage))write(failure_stage,'(a,i0)')"weighted derivative scaling index=",k
          return
        end if
      end do
    else
      if(present(failure_stage))failure_stage="energy-only current permanent"
      call evaluate_amplitude(spin,a,logabs,phase,condition,good)
      if(.not.good)return
      if(phase/=0)then
        call multiply_exp(phase,logabs-.5_dp*logq,v,good)
        if(.not.good)return
      end if
    end if
    reliable=.false.;weighted_sw=0
    if(use_batched_exchange)then
      call timing_start(profile_stamp)
      call exchange_hamiltonian_sums(model,a,spin,sw,sw_logscale,reliable, &
        check_roundoff=allow_exchange_fallback)
      call timing_end(pt_eloc,profile_stamp)
      if(.not.allow_exchange_fallback.and..not.all(reliable))then
        if(present(failure_stage))failure_stage="nonfinite/invalid batch exchange"
        return
      end if
      do c=1,3
        if(.not.reliable(c))cycle
        call multiply_exp(sw(c),sw_logscale-.5_dp*logq,weighted_sw(c),good)
        if(.not.good.and..not.allow_exchange_fallback)then
          if(present(failure_stage))failure_stage="batch exchange scaling"
          return
        end if
        reliable(c)=good
      end do
    end if
    do b=1,model%nbonds
      coupling=model%bond_jex(b)
      if(coupling==0)cycle
      i=model%bond_i(b);j=model%bond_j(b);c=1+(model%bond_kind(b)-1)/2
      if(c<1.or.c>3)return
      if(i==j)then
        diagonal=.75_dp*v
      else
        diagonal=.25_dp*real(spin(i)*spin(j),dp)*v
      end if
      hparts(c)=hparts(c)+coupling*diagonal/real(model%nsite,dp)
      if(i==j.or.spin(i)==spin(j))cycle
      if(reliable(c))cycle
      lo=min(i,j);hi=max(i,j)
      if(seen(lo,hi))then
        swap_value=swap_cache(lo,hi)
      else
        exchanged=spin;exchanged(i)=spin(j);exchanged(j)=spin(i)
        call evaluate_amplitude(exchanged,a,logabs,phase,condition,good)
        if(.not.good)then
          if(present(failure_stage))write(failure_stage,'(a,i0,a,i0)')"exchange permanent i=",i," j=",j
          return
        end if
        swap_value=0
        if(phase/=0)then
          if(present(failure_stage))failure_stage="weighted exchange amplitude scaling"
          call multiply_exp(phase,logabs-.5_dp*logq,swap_value,good)
          if(.not.good)return
        end if
        seen(lo,hi)=.true.;swap_cache(lo,hi)=swap_value
      end if
      hparts(c)=hparts(c)+.5_dp*coupling*swap_value/real(model%nsite,dp)
    end do
    do c=1,3
      if(reliable(c))hparts(c)=hparts(c)+.5_dp*weighted_sw(c)/real(model%nsite,dp)
    end do
    ok=ieee_is_finite(v).and.all(ieee_is_finite(d)).and.all(ieee_is_finite(hparts))
    if(present(failure_stage))then
      failure_stage="nonfinite weighted moments"
      if(ok)failure_stage=""
    end if
  end subroutine weighted_raw_observables

  subroutine multiply_exp(value,logfactor,result,ok)
    ! Combine in logarithms so a large exp(logfactor) cannot overflow before
    ! multiplication by a small permanent or minor.  Unrepresentable nonzero
    ! values are failures, not silently discarded samples.
    real(dp),intent(in)::value,logfactor
    real(dp),intent(out)::result
    logical,intent(out)::ok
    real(dp)::l
    result=0;ok=.false.
    if(.not.ieee_is_finite(value).or..not.ieee_is_finite(logfactor))return
    if(value==0)then
      ok=.true.;return
    end if
    l=log(abs(value))+logfactor
    if(l>log(huge(1.0_dp)))return
    result=sign(exp(l),value)
    ok=ieee_is_finite(result).and.result/=0
  end subroutine multiply_exp
end module rvb_full_support
