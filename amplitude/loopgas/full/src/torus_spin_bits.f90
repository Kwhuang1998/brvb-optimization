module torus_spin_bits
  use bvmc_precision, only: dp, i8
  implicit none
  private
  public :: paired_word_products, single_word_products, periodic_bond_neighbors
contains
  pure subroutine periodic_bond_neighbors(lx,ly,x_neighbor,y_neighbor)
    integer,intent(in):: lx,ly
    integer,intent(out):: x_neighbor(:),y_neighbor(:)
    integer::x,y,site
    do y=0,ly-1
      do x=0,lx-1
        site=1+x+lx*y
        x_neighbor(site)=1+modulo(x+1,lx)+lx*y
        y_neighbor(site)=1+x+lx*modulo(y+1,ly)
      end do
    end do
  end subroutine

  pure subroutine single_word_products(spin,lx,ly,last_column,products)
    integer,intent(in)::spin(:),lx,ly
    integer(i8),intent(in)::last_column
    real(dp),intent(out)::products(:)
    integer(i8)::bits,rot
    integer::n,site,dx,dy
    n=lx*ly
    bits=0_i8
    do site=1,n
      if(spin(site)>0)bits=ibset(bits,site-1)
    end do
    rot=bits
    do dx=0,lx-1
      do dy=0,ly-1
        products(1+dx+lx*dy)=n-2*popcnt(ieor(bits,ishftc(rot,lx*dy,n)))
      end do
      rot=ior(ishft(iand(rot,not(last_column)),1),ishft(iand(rot,last_column),1-lx))
    end do
  end subroutine

  ! Pack equal sets of complete rows in two words. A shift by half the
  ! height interchanges the words, so both vertical offsets share each rotation.
  pure subroutine paired_word_products(spin,lx,ly,last_column,mask,products)
    integer,intent(in)::spin(:),lx,ly
    integer(i8),intent(in)::last_column,mask
    real(dp),intent(out)::products(:)
    integer(i8)::bottom,top,bx,tx,by,ty
    integer::half,n,i,dx,dy,shift,d
    n=lx*ly
    half=n/2
    bottom=0_i8
    top=0_i8
    do i=1,half
      if(spin(i)>0) bottom=ibset(bottom,i-1)
      if(spin(i+half)>0) top=ibset(top,i-1)
    end do
    bx=bottom
    tx=top
    do dx=0,lx-1
      do dy=0,ly/2-1
        shift=lx*dy
        by=ior(iand(ishft(bx,shift),mask),ishft(tx,shift-half))
        ty=ior(iand(ishft(tx,shift),mask),ishft(bx,shift-half))
        d=1+dx+lx*dy
        products(d)=n-2*(popcnt(ieor(bottom,by))+popcnt(ieor(top,ty)))
        products(d+half)=n-2*(popcnt(ieor(bottom,ty))+popcnt(ieor(top,by)))
      end do
      bx=ior(ishft(iand(bx,not(last_column)),1),ishft(iand(bx,last_column),1-lx))
      tx=ior(ishft(iand(tx,not(last_column)),1),ishft(iand(tx,last_column),1-lx))
    end do
  end subroutine
end module
