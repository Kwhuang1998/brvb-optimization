program test_parallel
  use square_base
  use square_parallel
  implicit none
  type(result_t)::db(4,3,2),expected,tiny(1,1,1)
  integer::a,b,c,t,pass
  character(len=4096)::actual_text,expected_text
  logical::rows
  call parallel_init()
  do pass=1,2
    rows=pass==2;db=result_t()
    do c=1,2
      do b=1,3
        do a=1,4
          t=a-1+4*(b-1+3*(c-1))
          if(rows)t=a-1+4*(c-1)
          if(owns_task(t))call fill_result(a+4*b+12*c,db(a,b,c))
        end do
      end do
    end do
    call sync_results(db,rows)
    do c=1,2
      do b=1,3
        do a=1,4
          call fill_result(a+4*b+12*c,expected)
          write(actual_text,*)db(a,b,c)
          write(expected_text,*)expected
          if(actual_text/=expected_text)error stop 'MPI result synchronization mismatch'
        end do
      end do
    end do
  end do
  tiny=result_t()
  if(owns_task(0))call fill_result(99,tiny(1,1,1))
  call sync_results(tiny)
  call fill_result(99,expected)
  write(actual_text,*)tiny(1,1,1)
  write(expected_text,*)expected
  if(actual_text/=expected_text)error stop 'MPI zero-task rank synchronization mismatch'
  if(is_root())print *,'PASS: all fields, point/row ownership and zero-task ranks; ranks=',world_size
  call parallel_finish()
contains
  subroutine fill_result(id,r)
    integer,intent(in)::id
    type(result_t),intent(out)::r
    real(dp)::v(38)
    integer::i
    do i=1,38
      v(i)=100*id+i
    end do
    r=result_t(x=v(1:7),pg=v(8), &
      o=obs_t(e=v(9),number=v(10),objective=v(11),penalty=v(12),abar=v(13:18),bbar=v(19:24), &
      lambda=v(25),edge=v(26),eta=v(27),gap=v(28),gap_scaled=v(29),nsoft=v(30),kx=v(31),ky=v(32), &
      scale=v(33),soft_count=id+1),penalty_stage_e=v(34),penalty_stage_n=v(35),penalty_stage_f=v(36), &
      penalty_stage_pg=v(37),rho_final=v(38),status=id+2,neval=id+3,iterations=id+4,wall=id+5)
  end subroutine
end program
