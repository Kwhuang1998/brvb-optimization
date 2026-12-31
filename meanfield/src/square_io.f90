module square_io
  use square_opt
  implicit none
contains
  subroutine save_state(path,db,js2,js3,L,shift,opt)
    character(len=*),intent(in)::path
    type(result_t),intent(in)::db(:,:,:)
    real(dp),intent(in)::js2(:),js3(:),shift
    integer,intent(in)::L
    type(settings_t),intent(in)::opt
    integer::u,i,j,f,ios
    open(newunit=u,file=path,status='replace',iostat=ios)
    if(ios/=0)error stop 'Cannot create checkpoint; create output directory first'
    write(u,'(A)')'SQWICK_STATE_V1'
    write(u,*)size(js2),size(js3),L,shift,opt%exact_polish,opt%signed_amplitudes,opt%amp_max
    write(u,*)js2
    write(u,*)js3
    do j=1,size(js3)
      do i=1,size(js2)
        do f=1,4
          write(u,*)f,i,j,db(f,i,j)%x,db(f,i,j)%o%e,db(f,i,j)%status
        end do
      end do
    end do
    close(u)
  end subroutine
  subroutine load_state(path,db,js2,js3,L,shift,opt)
    character(len=*),intent(in)::path
    type(result_t),allocatable,intent(out)::db(:,:,:)
    real(dp),allocatable,intent(out)::js2(:),js3(:)
    integer,intent(out)::L
    real(dp),intent(out)::shift
    type(settings_t),intent(in)::opt
    character(len=80)::magic
    integer::u,nx,ny,i,j,f,ii,jj,ff,ios
    real(dp)::amp
    logical::exact,signed_amp
    open(newunit=u,file=path,status='old',iostat=ios)
    if(ios/=0)error stop 'Cannot open checkpoint'
    read(u,'(A)',iostat=ios)magic
    if(ios/=0.or.trim(magic)/='SQWICK_STATE_V1')error stop 'Unknown checkpoint format'
    read(u,*,iostat=ios)nx,ny,L,shift,exact,signed_amp,amp
    if(ios/=0.or.nx<1.or.ny<1)error stop 'Invalid checkpoint header'
    if(signed_amp.neqv.opt%signed_amplitudes)error stop 'signed_amplitudes differs from checkpoint'
    if(amp>opt%amp_max+1.e-9_dp)error stop 'amp_max cannot be smaller than checkpoint bound'
    allocate(db(4,nx,ny),js2(nx),js3(ny));db=result_t()
    read(u,*,iostat=ios)js2
    if(ios/=0)error stop 'Truncated checkpoint J2 grid'
    read(u,*,iostat=ios)js3
    if(ios/=0)error stop 'Truncated checkpoint J3 grid'
    do j=1,ny
      do i=1,nx
        do f=1,4
          read(u,*,iostat=ios)ff,ii,jj,db(f,i,j)%x,db(f,i,j)%o%e,db(f,i,j)%status
          if(ios/=0)error stop 'Truncated checkpoint'
          if(ff/=f.or.ii/=i.or.jj/=j)error stop 'Checkpoint index mismatch'
          ! Number, gradient and energy must be reevaluated on the target mesh.
        end do
      end do
    end do
    close(u)
  end subroutine
  subroutine write_header(u)
    integer,intent(in)::u
    write(u,'(A)')'J2,J3,L,mesh_shift,family,status,amplitude_wall,E_wick,objective,penalty,'// &
    'number,number_error,pg_inf,gap_trial,gap_scaled,n_soft,soft_count,lambda_trial,lambda_edge,eta,'// &
    'Q_ansatz_x_pi,Q_ansatz_y_pi,k_gap_x_pi,k_gap_y_pi,P2,P3,F1,F2,F3,q_parameter_pi,log_eta,'// &
    'Abar_x,Abar_y,Abar_xy,Abar_xmy,Abar_2x,Abar_2y,Bbar_x,Bbar_y,Bbar_xy,Bbar_xmy,Bbar_2x,Bbar_2y,'// &
    'evaluations,iterations,E_penalty_stage,n_penalty_stage,F_penalty_stage,pg_penalty_stage,rho_final'
  end subroutine
  subroutine write_row(u,r,f,j2,j3,L,shift)
    integer,intent(in)::u,f,L
    type(result_t),intent(in)::r
    real(dp),intent(in)::j2,j3,shift
    real(dp)::qx,qy
    qx=1;qy=1
    select case(f)
    case(2);qy=0
    case(3);qx=r%x(6)
    case(4);qx=r%x(6);qy=qx
    end select
    write(u,'(*(g0,:,","))')j2,j3,L,shift,trim(names(f)),r%status,r%wall, &
      r%o%e,r%o%objective,r%o%penalty,r%o%number,r%o%number-1,r%pg,r%o%gap,r%o%gap_scaled, &
      r%o%nsoft,r%o%soft_count,r%o%lambda,r%o%edge,r%o%eta,qx,qy,r%o%kx/pi,r%o%ky/pi, &
      r%x,r%o%abar,r%o%bbar,r%neval,r%iterations, &
      r%penalty_stage_e,r%penalty_stage_n,r%penalty_stage_f,r%penalty_stage_pg,r%rho_final
  end subroutine
  subroutine save_csv(prefix,db,js2,js3,L,shift,mask)
    character(len=*),intent(in)::prefix
    type(result_t),intent(in)::db(:,:,:)
    real(dp),intent(in)::js2(:),js3(:),shift
    integer,intent(in)::L
    logical,intent(in)::mask(4)
    integer::u,v,i,j,f,best,nvalid,ios,nmissing
    real(dp)::e2,de,emin
    character(len=18)::label
    logical::complete
    open(newunit=u,file=trim(prefix)//'_branches.csv',status='replace',iostat=ios)
    if(ios/=0)error stop 'Cannot create CSV output; create output directory first'
    call write_header(u)
    open(newunit=v,file=trim(prefix)//'_best.csv',status='replace',iostat=ios)
    if(ios/=0)error stop 'Cannot create best.csv'
    write(v,'(A)')'J2,J3,L,best_family,canonical_family,E_wick,number_error,pg_inf,gap_scaled,n_soft,'// &
                  'Q_ansatz_x_pi,Q_ansatz_y_pi,distinct_margin,n_valid_families,complete_comparison'
    nmissing=0
    do j=1,size(js3)
      do i=1,size(js2)
        best=0;nvalid=0;emin=big
        do f=1,4
          if(.not.mask(f))cycle
          call write_row(u,db(f,i,j),f,js2(i),js3(j),L,shift)
          if(db(f,i,j)%status/=0)cycle
          nvalid=nvalid+1
          if(db(f,i,j)%o%e<emin-1.e-9_dp)then;best=f;emin=db(f,i,j)%o%e;end if
        end do
        complete=all(mask).and.nvalid==4
        if(.not.complete)nmissing=nmissing+1
        if(best==0)then
          write(v,'(*(g0,:,","))')js2(i),js3(j),L,'unresolved','unresolved',big,0,0,0,0,0,0,0,nvalid,0
          cycle
        end if
        label=canonical_family(best,db(best,i,j)%x(6))
        e2=big
        do f=1,4
          if(db(f,i,j)%status/=0)cycle
          if(trim(canonical_family(f,db(f,i,j)%x(6)))==trim(label))cycle
          e2=min(e2,db(f,i,j)%o%e)
        end do
        de=e2-emin
        select case(best)
        case(1)
          write(v,'(*(g0,:,","))')js2(i),js3(j),L,trim(names(best)),trim(label),emin, &
           db(best,i,j)%o%number-1,db(best,i,j)%pg,db(best,i,j)%o%gap_scaled,db(best,i,j)%o%nsoft,1,1,de,nvalid,merge(1,0,complete)
        case(2)
          write(v,'(*(g0,:,","))')js2(i),js3(j),L,trim(names(best)),trim(label),emin, &
           db(best,i,j)%o%number-1,db(best,i,j)%pg,db(best,i,j)%o%gap_scaled,db(best,i,j)%o%nsoft,1,0,de,nvalid,merge(1,0,complete)
        case(3)
          write(v,'(*(g0,:,","))')js2(i),js3(j),L,trim(names(best)),trim(label),emin, &
           db(best,i,j)%o%number-1,db(best,i,j)%pg,db(best,i,j)%o%gap_scaled,db(best,i,j)%o%nsoft, &
           db(best,i,j)%x(6),1,de,nvalid,merge(1,0,complete)
        case(4)
          write(v,'(*(g0,:,","))')js2(i),js3(j),L,trim(names(best)),trim(label),emin, &
           db(best,i,j)%o%number-1,db(best,i,j)%pg,db(best,i,j)%o%gap_scaled,db(best,i,j)%o%nsoft, &
           db(best,i,j)%x(6),db(best,i,j)%x(6),de,nvalid,merge(1,0,complete)
        end select
      end do
    end do
    close(u);close(v)
    write(*,'(A,I0,A,I0)')'comparison complete at ',size(js2)*size(js3)-nmissing,' / ',size(js2)*size(js3)
    if(nmissing>0)write(*,'(A)')'WARNING: incomplete cells are flagged, not certified phase winners.'
  end subroutine
  function canonical_family(f,t) result(label)
    integer,intent(in)::f
    real(dp),intent(in)::t
    character(len=18)::label
    label=names(f)
    if(f>=3.and.t>1-1.e-5_dp)label='neel'
    if(f==3.and.t<1.e-5_dp)label='stripe'
  end function
end module
