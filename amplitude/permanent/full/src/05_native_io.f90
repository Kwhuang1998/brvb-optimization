module native_io
  use iso_c_binding,only:c_int,c_char,c_null_char
  implicit none
  private
  public::replace_file,remove_file
  interface
    integer(c_int) function c_rename(old,new) bind(C,name='rename')
      import c_int,c_char
      character(c_char),intent(in)::old(*),new(*)
    end function
  end interface
contains
  subroutine replace_file(old,new,ok)
    character(*),intent(in)::old,new
    logical,intent(out)::ok
    ok=c_rename(trim(old)//c_null_char,trim(new)//c_null_char)==0
  end subroutine
  subroutine remove_file(path)
    character(*),intent(in)::path
    integer::u,ios
    open(newunit=u,file=path,status='old',iostat=ios)
    if(ios==0)close(u,status='delete')
  end subroutine
end module
