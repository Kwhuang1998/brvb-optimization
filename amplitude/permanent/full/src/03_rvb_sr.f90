module rvb_sr
  use bvmc_precision, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: sr_direction

  interface
    subroutine dsyev(jobz,uplo,n,a,lda,w,work,lwork,info)
      import dp
      character(len=1), intent(in) :: jobz,uplo
      integer, intent(in) :: n,lda,lwork
      real(dp), intent(inout) :: a(lda,*),work(*)
      real(dp), intent(out) :: w(*)
      integer, intent(out) :: info
    end subroutine dsyev
  end interface

contains

  ! The caller constructs cov=<delta O delta O^T> and
  ! grad=2<delta O (E_loc-<E_loc>)> from freshly equilibrated samples.
  ! mean_o is retained in the public interface for diagnostics and validation;
  ! it does not enter the solve because the supplied covariance is centered.
  ! No diagonal shift is applied to discarded directions.  The retained-space
  ! regularization is relative to the largest positive covariance eigenvalue.
  ! Normalizing theta removes an overall scale only, not all site-gauge modes.
  subroutine sr_direction(theta,mean_o,cov,grad,active,eta,cutoff,regularizer, &
                          max_step,delta,eigenvalues,nret,ok,remove_radial,clip_scale)
    real(dp), intent(in) :: theta(:),mean_o(:),cov(:,:),grad(:)
    logical, intent(in) :: active(:)
    logical, optional, intent(in) :: remove_radial
    real(dp), optional, intent(out) :: clip_scale
    logical :: project_radial
    real(dp), intent(in) :: eta,cutoff,regularizer,max_step
    real(dp), intent(out) :: delta(:),eigenvalues(:)
    integer, intent(out) :: nret
    logical, intent(out) :: ok
    integer :: m,na,i,j,k,lwork,info
    integer, allocatable :: ix(:)
    real(dp), allocatable :: vectors(:,:),spectrum(:),work(:),direction(:),radial(:)
    real(dp) :: query(1),lmax,threshold,coefficient,rnorm2,dnorm,scaled_norm,denom

    ok=.false.; nret=0; delta=0.0_dp; eigenvalues=0.0_dp
    if(present(clip_scale))clip_scale=1.0_dp
    m=size(theta)
    if (m<1 .or. size(mean_o)/=m .or. size(grad)/=m .or. size(active)/=m) return
    if (size(cov,1)/=m .or. size(cov,2)/=m .or. size(delta)/=m) return
    na=count(active)
    if (size(eigenvalues)<na) return
    if (.not.all(ieee_is_finite(theta)) .or. .not.all(ieee_is_finite(mean_o))) return
    if (.not.all(ieee_is_finite(grad)) .or. .not.all(ieee_is_finite(cov))) return
    if (.not.all(ieee_is_finite([eta,cutoff,regularizer,max_step]))) return
    if (eta<0.0_dp .or. cutoff<0.0_dp .or. cutoff>=1.0_dp) return
    if (regularizer<0.0_dp .or. max_step<=0.0_dp) return
    if (na==0) then
      ok=.true.
      return
    end if

    allocate(ix(na),vectors(na,na),spectrum(na),direction(na),radial(na))
    k=0
    do i=1,m
      if (.not.active(i)) cycle
      k=k+1; ix(k)=i
    end do
    do j=1,na
      do i=1,na
        ! Multiplying before addition avoids overflow for finite large inputs.
        vectors(i,j)=0.5_dp*cov(ix(i),ix(j))+0.5_dp*cov(ix(j),ix(i))
      end do
    end do
    call dsyev('V','U',na,vectors,na,spectrum,query,-1,info)
    if (info/=0 .or. .not.ieee_is_finite(query(1))) return
    lwork=max(1,3*na-1,ceiling(query(1)))
    allocate(work(lwork))
    call dsyev('V','U',na,vectors,na,spectrum,work,lwork,info)
    if (info/=0 .or. .not.all(ieee_is_finite(spectrum))) return
    eigenvalues(1:na)=spectrum
    lmax=maxval(spectrum)
    if (lmax<=0.0_dp) then
      ! There is no positive metric direction.  The caller must diagnose
      ! sampling rank/variance rather than infer stationarity from delta=0.
      ok=.true.
      return
    end if
    threshold=cutoff*lmax
    direction=0.0_dp
    do k=1,na
      if (spectrum(k)<=threshold .or. spectrum(k)<=0.0_dp) cycle
      denom=spectrum(k)+regularizer*lmax
      if (.not.ieee_is_finite(denom) .or. denom<=0.0_dp) return
      coefficient=-eta*dot_product(vectors(:,k),grad(ix))/denom
      direction=direction+coefficient*vectors(:,k)
      nret=nret+1
    end do
    if (.not.all(ieee_is_finite(direction))) then
      nret=0
      return
    end if

    ! Remove the normalization direction within the active parameter set.
    ! In the AB control all inactive amplitudes are exactly zero.  We never
    ! create a component on an inactive parameter while doing this projection.
    project_radial=.true.
    if(present(remove_radial))project_radial=remove_radial
    radial=theta(ix)
    rnorm2=dot_product(radial,radial)
    if (project_radial.and.rnorm2>tiny(1.0_dp)) &
      direction=direction-radial*(dot_product(radial,direction)/rnorm2)
    ! A scaled norm avoids overflow when a noisy direction is very large.
    dnorm=maxval(abs(direction))
    if (dnorm>0.0_dp) then
      scaled_norm=sqrt(sum((direction/dnorm)**2))
      if (dnorm>max_step/scaled_norm)then
        ! Feedback must account for this cap before multiplying the direction
        ! again in a line search. Otherwise a half-step after clipping can be
        ! followed by the same rejected capped step on the next iteration.
        if(present(clip_scale))clip_scale=(max_step/dnorm)/scaled_norm
        direction=(direction/dnorm)*(max_step/scaled_norm)
      end if
    end if
    if (.not.all(ieee_is_finite(direction))) then
      nret=0
      return
    end if
    delta(ix)=direction
    ok=.true.
  end subroutine sr_direction

end module rvb_sr
