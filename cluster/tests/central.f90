program check_central
  use mf_base
  use ieee_arithmetic, only: ieee_is_finite
  use mf_c9_model
  implicit none
  call verify(5,.155_dp,.54_dp,[.19413339066733204_dp,.15126929389129334_dp,-.010678944859489989_dp, &
    .18281040695778283_dp,0._dp,0._dp],-.5007625988985275_dp,-.18355965936290475_dp,0._dp)
  call verify(6,.325_dp,.48_dp,[.300788082898089_dp,.10804288404997026_dp,.061085195836687756_dp, &
    0._dp,0._dp,0._dp],-.47389919294795557_dp,-.08473910568993087_dp,-.08473910568993191_dp)
contains
  subroutine verify(fam,j2,j3,x,energy,dx,dy)
    integer,intent(in) :: fam
    real(dp),intent(in) :: j2,j3,x(6),energy,dx,dy
    type(mf_context) :: ctx
    type(mf_result) :: r
    real(dp) :: g(6),err
    call init_context(ctx,48,j2,j3)
    call evaluate(ctx,fam,x,r,g)
    if(r%info/=0.or.r%pmin<=0.or.r%nerr>1.e-7_dp) error stop 'C9 normalization'
    err=max(abs(r%energy-energy),abs(r%Dx-dx),abs(r%Dy-dy), &
      abs(sum(r%anchor_energy)/4-r%energy),abs(dot_product(ctx%J,sum(r%bond,dim=1))/4-r%energy))
    print '(a,a,es12.4)',trim(family_name(fam)),' C9 maximum error ',err
    if(.not.ieee_is_finite(err).or.err>1.e-8_dp) error stop 'C9 comparison'
  end subroutine
end program
