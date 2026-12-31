program parent_probe
 use mf_base
 use mf_parent
 implicit none
 type(mf_context) :: c
 type(mf_result) :: r
 integer L,fam,i
 real(dp) j2,j3,x(6),g(6),z(12),jac(12,6)
 character(len=128) arg
 if(command_argument_count()<4)error stop 'L J2 J3 family x1..x6'
 call get_command_argument(1,arg);read(arg,*)L
 call get_command_argument(2,arg);read(arg,*)j2
 call get_command_argument(3,arg);read(arg,*)j3
 call get_command_argument(4,arg);read(arg,*)fam
 if(fam>4)error stop 'parent_probe handles the four uniform families'
 x=0
 do i=1,min(6,command_argument_count()-4)
  call get_command_argument(i+4,arg);read(arg,*)x(i)
 end do
 call init_context(c,L,j2,j3)
 call evaluate(c,fam,x,r,g)
 call coefficients(fam,x,z,jac)
 print '(I0)',r%info
 print '(5ES25.16)',r%lambda,r%gap,r%nerr,r%eta,r%lc
 print '(12ES25.16)',z
end program
