! Single-process backend; OpenMP in square_driver remains available.
module square_parallel
  use square_base, only: result_t
  implicit none
  integer :: world_rank=0, world_size=1
contains
  subroutine parallel_init()
  end subroutine
  subroutine parallel_finish()
  end subroutine
  logical function is_root()
    is_root=.true.
  end function
  logical function owns_task(index)
    integer,intent(in)::index
    owns_task=.true.
  end function
  subroutine sync_results(db,rows)
    type(result_t),intent(inout)::db(:,:,:)
    logical,optional,intent(in)::rows
  end subroutine
end module
