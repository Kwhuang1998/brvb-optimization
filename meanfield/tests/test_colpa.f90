! Optional independent LAPACK/oneMKL validation of the analytic 2x2 kernel.
program test_colpa
  use square_base
  implicit none
  complex(dp)::u(2,2),kmat(2,2),h(2,2),z(2,2),cov(2,2),work(32),expected(2,2),usig(2,2)
  real(dp)::eval(2),rwork(16),xi,delta,w,err,maxerr,v
  integer::i,j,it,info
  type(rng_t)::rng
  call init_rng(rng,321_int64);maxerr=0
  do it=1,100
    xi=0.2_dp+2*uniform(rng);delta=0.95_dp*xi*(2*uniform(rng)-1)
    h=cmplx(0.0_dp,0.0_dp,dp);h(1,1)=xi;h(2,2)=xi
    h(1,2)=cmplx(0.0_dp,delta,dp);h(2,1)=conjg(h(1,2))
    u=h
    call zpotrf('U',2,u,2,info)
    if(info/=0)error stop 'ZPOTRF failed'
    u(2,1)=0;usig=u;usig(:,2)=-usig(:,2)
    kmat=matmul(usig,conjg(transpose(u)))
    call zheev('V','U',2,kmat,2,eval,work,32,rwork,info)
    if(info/=0)error stop 'ZHEEV failed'
    w=sqrt((xi-abs(delta))*(xi+abs(delta)))
    if(maxval(abs(eval-[-w,w]))>1.e-11_dp)error stop 'Colpa eigenvalue mismatch'
    z=kmat
    do j=1,2;z(:,j)=z(:,j)*sqrt(abs(eval(j)));end do
    call ztrtrs('U','N','N',2,2,u,2,z,2,info)
    if(info/=0)error stop 'ZTRTRS failed'
    do i=1,2
      do j=1,2
        cov(i,j)=z(i,2)*conjg(z(j,2))
      end do
    end do
    v=delta**2/(2*w*(xi+w))
    expected(1,1)=1+v;expected(2,2)=v
    expected(1,2)=cmplx(0.0_dp,-delta/(2*w),dp)
    expected(2,1)=conjg(expected(1,2))
    err=maxval(abs(cov-expected));maxerr=max(maxerr,err)
    if(err>1.e-11_dp)error stop 'Colpa covariance mismatch'
  end do
  write(*,'(A,ES13.5)')'PASS: 100 Colpa spectra and covariance matrices. max error=',maxerr
end program
