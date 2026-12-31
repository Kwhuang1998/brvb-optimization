program check64
  use bvmc_precision, only: dp,i8
  use torus_spin_bits, only: single_word_products,periodic_bond_neighbors
  use loop_gradient, only: make_layout,block_layout,to_matrix,to_vector,block_derivatives,observation
  implicit none
  integer,parameter::lx=8,ly=8,n=64,np=n*(n-1)/2
  integer::spin(n),nx(n),ny(n),i,j,row,col,x,y,site,target,trial,dx,dy,expected,g
  integer::perm(8),partner(n,2),orders(4)
  integer(i8)::last,rng
  real(dp)::products(n),avec(np),back(np),a(n,n),b(n,n),h(8,8),guide(8,8),d(8,8),factor
  real(dp)::num,den,cof(8,8),der(np),store_der(np),w,plus,minus,eps
  type(block_layout)::layout
  if(bit_size(last)/=64.or.maskr(n,kind=i8)/=not(0_i8))error stop 'full-width mask mismatch'
  last=0_i8
  do i=lx,n,lx
    last=ibset(last,i-1)
  end do
  call periodic_bond_neighbors(lx,ly,nx,ny)
  rng=836173_i8
  do trial=1,72
    do i=1,n
      rng=modulo(48271_i8*rng,2147483647_i8)
      spin(i)=merge(1,-1,btest(rng,3))
    end do
    if(trial<=64)then
      spin=-1;spin(trial)=1
    endif
    call single_word_products(spin,lx,ly,last,products)
    do dy=0,ly-1
      do dx=0,lx-1
        expected=0
        do y=0,ly-1
          do x=0,lx-1
            site=1+x+lx*y
            target=1+mod(x+dx,lx)+lx*mod(y+dy,ly)
            expected=expected+spin(site)*spin(target)
            if(dx==1.and.dy==0.and.nx(site)/=target)error stop 'x neighbor'
            if(dx==0.and.dy==1.and.ny(site)/=target)error stop 'y neighbor'
          end do
        end do
        if(products(1+dx+lx*dy)/=expected)error stop 'full-width rotation'
      end do
    end do
  end do
  call make_layout(layout,lx,ly,4)
  if(layout%ng/=4.or.layout%param(1,2)/=1.or.maxval(layout%param)/=2016)error stop 'full C parameter index'
  do g=1,4
    if(layout%first(g+1)-layout%first(g)/=16)error stop 'tile sites'
  end do
  do i=1,np
    avec(i)=0.8_dp+sin(i*.777_dp)
  end do
  call to_matrix(avec,a)
  call to_vector(a,back)
  if(any(back/=avec).or.any(a/=-transpose(a)))error stop 'antisymmetric roundtrip'
  do col=1,8
    do row=1,8
      h(row,col)=0.4_dp+sin(2.5_dp*row+3.1_dp*col)
    enddo
  enddo
  h(3,5)=0._dp
  guide=max(abs(h),.04_dp)
  num=0;den=0;cof=0
  call enumerate(1,0)
  call block_derivatives(8,h,guide,factor,d)
  if(abs(factor-num/den)>1e-11_dp.or.maxval(abs(d-cof/den))>1e-10_dp)error stop '8! block/cofactors including zero entry'
  h(1:2,1)=[1._dp,-1._dp];h(1:2,2)=[1._dp,1._dp];guide=1._dp
  call block_derivatives(2,h,guide,factor,d)
  if(abs(factor)>1e-14_dp.or.abs(d(1,1)-.5_dp)>1e-14_dp)error stop 'zero permanent, nonzero gradient'
  ! In this coloring two tiles are fully up and two fully down. Each full tile
  ! must split into two k=8 blocks, with distinct partners in the two layers.
  spin=merge(1,-1,layout%groups<=2)
  do i=1,32
    j=32+i
    partner(i,1)=j;partner(j,1)=i
    j=33+mod(i+1,32)
    partner(i,2)=j;partner(j,2)=i
  enddo
  b=max(abs(a),.04_dp)
  call observation(layout,spin,partner,a,b,w,store_der)
  eps=1.e-5_dp
  do i=1,32
    j=32+i
    a(i,j)=a(i,j)+eps;a(j,i)=-a(i,j)
    call observation(layout,spin,partner,a,b,plus,der)
    a(i,j)=a(i,j)-2*eps;a(j,i)=-a(i,j)
    call observation(layout,spin,partner,a,b,minus,der)
    a(i,j)=a(i,j)+eps;a(j,i)=-a(i,j)
    if(abs((plus-minus)/(2*eps)-store_der(layout%param(i,j)))>5e-8_dp)error stop 'whole-tiling derivative'
  enddo
  print '(a)','PASS: full-width mask, 72 colorings x 64 translations, NN maps, 4x4 tiles, 2016 amplitudes.'
  print '(a)','PASS: all 8! assignments and 64 cofactors, zero signed permanent, whole-tiling finite differences.'
contains
  recursive subroutine enumerate(r,used)
    integer,intent(in)::r,used
    integer::c,t,z
    real(dp)::product_h,product_g,minor
    if(r==9)then
      product_h=1;product_g=1
      do z=1,8
        product_h=product_h*h(z,perm(z));product_g=product_g*guide(z,perm(z))
      enddo
      num=num+product_h;den=den+product_g
      do z=1,8
        minor=1
        do t=1,8
          if(t/=z)minor=minor*h(t,perm(t))
        enddo
        cof(z,perm(z))=cof(z,perm(z))+minor
      enddo
      return
    endif
    do c=1,8
      if(btest(used,c-1))cycle
      perm(r)=c
      call enumerate(r+1,ibset(used,c-1))
    enddo
  end subroutine
end program
