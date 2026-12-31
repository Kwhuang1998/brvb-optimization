module rvb_stop_policy
  use bvmc_precision,only:dp
  implicit none
contains
  pure subroutine gradient_relay_decision(g,gse,tol,promotion_tol,ns,max_samples,epoch,epoch_limit, &
      converged,promote,capped,excess)
    real(dp),intent(in)::g(:),gse(:),tol,promotion_tol
    integer,intent(in)::ns,max_samples,epoch,epoch_limit
    logical,intent(out)::converged,promote,capped
    real(dp),intent(out)::excess
    excess=maxval(max(abs(g)-gse,0._dp))
    converged=ns==max_samples.and.excess<tol
    capped=.not.converged.and.epoch_limit>0.and.epoch>=epoch_limit
    promote=.not.converged.and..not.capped.and.ns<max_samples.and.excess<promotion_tol
  end subroutine

  pure subroutine gradient_energy_pair_stop(has_previous,e,se,previous_e,previous_se,g,gse, &
      gradient_tol,energy_tol,passed,excess,change,change_limit)
    logical,intent(in)::has_previous
    real(dp),intent(in)::e,se,previous_e,previous_se,g(:),gse(:),gradient_tol,energy_tol
    logical,intent(out)::passed
    real(dp),intent(out)::excess,change,change_limit
    ! Empirical coarse-scan rule, not a confidence bound on stationarity.
    excess=max(0._dp,maxval(abs(g)-2*gse))
    change_limit=max(energy_tol,2*sqrt(se**2+previous_se**2))
    change=-1
    if(has_previous)change=abs(e-previous_e)
    passed=has_previous.and.excess<gradient_tol.and.change<change_limit
  end subroutine
end module
