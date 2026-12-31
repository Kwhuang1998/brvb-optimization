program evaluate_c9
 use mf_base
 use mf_c9_model
 use omp_lib
 implicit none
 type(mf_context)::c
 type(mf_result)::r
 integer L,fam,i,rep,nrep
 real(dp) j2,j3,x(6),g(6),t0,t1,xx(6)
 character(len=120)arg
 if(command_argument_count()<4)error stop 'L J2 J3 family x1..x6 [repeat]'
 call get_command_argument(1,arg);read(arg,*)L
 call get_command_argument(2,arg);read(arg,*)j2
 call get_command_argument(3,arg);read(arg,*)j3
 call get_command_argument(4,arg);read(arg,*)fam
 x=0
 do i=1,min(6,command_argument_count()-4)
  call get_command_argument(i+4,arg);read(arg,*)x(i)
 end do
 nrep=1
 if(command_argument_count()>=11)then;call get_command_argument(11,arg);read(arg,*)nrep;end if
 call init_context(c,L,j2,j3)
 t0=omp_get_wtime()
 do rep=1,nrep
  xx=x
  if(nrep>1)xx(1)=xx(1)+1e-5_dp*mod(rep,5)
  call evaluate(c,fam,xx,r,g)
 end do
 t1=omp_get_wtime()
 print '(I0)',r%info
 print '(10ES25.16)',r%energy,r%ewick,r%lambda,r%gap,r%nerr,r%Dx,r%Dy,r%pmin,r%pmax,r%su2_error
 print '(6ES25.16)',g
 print '(4ES25.16)',r%number
 do i=1,4;print '(6ES25.16)',r%bond(i,:);end do
 print '(4ES25.16)',r%anchor_energy
 print '(2ES25.16)',t1-t0,(t1-t0)/nrep
end program
