program check_run
  use iso_fortran_env, only: dp=>real64
  use ieee_arithmetic
  implicit none
  character(4096) :: line,summary,last
  character(128) :: path,kind
  integer :: f,ios,fields,batches,i,point,batch,seed,draws,updates
  real(dp) :: j2,j3,energy,se,ratio,ess
  call get_command_argument(1,path)
  open(newunit=f,file=trim(path)//'/trace.csv',status='old')
  read(f,'(a)') line
  fields=commas(line); batches=0
  do
    read(f,'(a)',iostat=ios) line
    if(is_iostat_end(ios)) exit
    if(ios/=0.or.commas(line)/=fields) error stop 'Malformed trace'
    read(line,*) point,j2,j3,batch,kind,seed,draws,updates,energy,se,ratio,ess
    if(.not.all(ieee_is_finite([energy,se,ratio,ess]))) error stop 'Nonfinite result'
    if(draws/=512.or.se<0.or.ess<=0.or.ess>draws+1.e-6_dp) error stop 'Invalid statistics'
    if(index(line,'NaN')>0.or.index(line,'Inf')>0) error stop 'Invalid diagnostic'
    batches=batches+1; last=line
  end do
  close(f)
  if(batches/=5.or.updates/=3.or.kind/='independent') error stop 'Review protocol'
  open(newunit=f,file=trim(path)//'/scan.csv',status='old')
  read(f,'(a)') line
  read(f,'(a)') summary
  if(summary/=last) error stop 'Inconsistent summary'
  read(f,'(a)',iostat=ios) line
  if(.not.is_iostat_end(ios)) error stop 'Unexpected summary row'
  close(f)
  print '(a,a,f15.10)','PASS '//trim(path),'  E/N = ',energy
contains
  integer function commas(row)
    character(*),intent(in) :: row
    integer :: k
    commas=0
    do k=1,len_trim(row)
      if(row(k:k)==',') commas=commas+1
    end do
  end function
end program
