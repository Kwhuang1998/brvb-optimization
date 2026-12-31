module spin_sampler
  use rvb_statistics
  use complementary_permanents
  use random_stream
  implicit none
  private
  public :: sample_spins
contains
  subroutine sample_spins(g,k,z,parent,j2,j3,seed,draws,burn,ev)
    type(lattice),intent(in) :: g
    type(spin_kernel),intent(inout) :: k
    type(state),intent(in) :: z
    logical,intent(in) :: parent
    real(dp),intent(in) :: j2,j3
    integer(i8),intent(in) :: seed
    integer,intent(in) :: draws,burn
    type(estimate),intent(out) :: ev
    type(wave) :: psi
    type(stream) :: rng
    integer :: i,j,tmp,order(36),spin(36),accepted,local
    real(dp) :: stats(12),floor2,guide,a,h,w
    call k%set_bonds(z%a)
    call rng%seed(seed+rank_id)
    spin(:18)=-1; spin(19:)=1
    call compute_wave(k,spin,psi)
    floor2=max(1.e-22_dp,psi%p**2*1.e-10_dp)
    order=[(i,i=1,36)]
    do i=1,35
      j=i-1+rng%pick(37-i)
      tmp=order(i); order(i)=order(j); order(j)=tmp
    end do
    spin=-1; spin(order(:18))=1
    call compute_wave(k,spin,psi)
    guide=psi%p**2+floor2; accepted=0
    do i=1,burn
      call exchange()
    end do
    accepted=0; stats=0
    local=draws/ranks+merge(1,0,rank_id<mod(draws,ranks))
    do i=1,local
      do j=1,6
        call exchange()
      end do
      a=psi%p; h=action(k,g,psi,j2,j3); w=a*a/guide
      stats(1:4)=stats(1:4)+[1._dp,w,a*h/guide,w*w]
      if(a<0) stats(6)=stats(6)+w
      stats(7:9)=stats(7:9)+2*a*psi%grad/guide
      stats(10:12)=stats(10:12)+2*h*psi%grad/guide
    end do
    stats(5)=accepted
    call summarize(stats,z,parent,.false.,draws,ev)
  contains
    subroutine exchange()
      integer :: r,s,dir
      real(dp) :: v
      r=rng%pick(36)
      if(rng%pick(4)==1) then
        do
          s=rng%pick(36)
          if(spin(r)/=spin(s)) exit
        end do
      else
        dir=rng%pick(4); s=k%nn(dir,r)
        if(spin(r)==spin(s)) return
      end if
      v=psi%exchange(r,s)
      if(rng%uniform()*guide<v*v+floor2) then
        spin(r)=-spin(r); spin(s)=-spin(s)
        call compute_wave(k,spin,psi)
        call require(abs(abs(v)-abs(psi%p))<5.e-9_dp*(1+abs(v)+abs(psi%p)),'Exchange mismatch')
        guide=psi%p**2+floor2; accepted=accepted+1
      end if
    end subroutine
  end subroutine
end module
