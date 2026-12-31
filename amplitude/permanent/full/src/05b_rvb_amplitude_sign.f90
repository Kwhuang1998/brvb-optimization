! Only scalar summaries, called once per round on rank zero; no new samples.
module rvb_amplitude_sign
  use iso_fortran_env, only: real64
  implicit none
  private
  public :: write_amplitude_sign
contains
  subroutine write_amplitude_sign(filename, theta, lx, ly, phase, epoch)
    character(*),intent(in) :: filename, phase
    real(real64),intent(in) :: theta(:)
    integer,intent(in) :: lx,ly,epoch
    real(real64) :: a(lx*ly,lx*ly),vals(lx*ly/2),stats(6,2),tol
    integer :: i,j,k,ix,iy,target,orient,count_a,unit,neg(2),zeros(2)
    integer,parameter :: dx(2)=[2,1],dy(2)=[1,2]
    logical :: exists
    a=0;k=0
    do i=1,lx*ly-1
      do j=i+1,lx*ly
        k=k+1;a(i,j)=theta(k);a(j,i)=-theta(k)
      end do
    end do
    ! Native optimization pins theta(1)=1. Do not perform any local gauge fixing.
    tol=1e-12_real64*max(1.0_real64,maxval(abs(a)))
    do orient=1,2
      count_a=0
      do i=1,lx*ly
        ix=modulo(i-1,lx);iy=(i-1)/lx
        if(modulo(ix+iy,2)/=0)cycle
        target=1+modulo(ix+dx(orient),lx)+lx*modulo(iy+dy(orient),ly)
        count_a=count_a+1;vals(count_a)=a(i,target)
      end do
      stats(1,orient)=a(1,1+modulo(dx(orient),lx)+lx*modulo(dy(orient),ly))
      stats(2,orient)=sum(vals(:count_a))/count_a
      stats(3,orient)=sqrt(sum((vals(:count_a)-stats(2,orient))**2)/count_a)
      stats(4,orient)=minval(vals(:count_a));stats(5,orient)=maxval(vals(:count_a))
      stats(6,orient)=real(count_a,real64)
      neg(orient)=count(vals(:count_a)<-tol);zeros(orient)=count(abs(vals(:count_a))<=tol)
    end do
    inquire(file=filename,exist=exists)
    open(newunit=unit,file=filename,position='append')
    if(.not.exists)write(unit,'(a)')'phase,epoch,a10_reference,'// &
      'a21_origin,a21_mean,a21_spatial_std,a21_min,a21_max,a21_negative,a21_zero,'// &
      'a12_origin,a12_mean,a12_spatial_std,a12_min,a12_max,a12_negative,a12_zero,origin_count,sign_tolerance'
    write(unit,'(a,",",i0,6(",",es20.11),2(",",i0),5(",",es20.11),3(",",i0),",",es20.11)') &
      trim(phase),epoch,a(1,2),stats(:5,1),neg(1),zeros(1),stats(:5,2),neg(2),zeros(2),count_a,tol
    close(unit)
  end subroutine
end module
