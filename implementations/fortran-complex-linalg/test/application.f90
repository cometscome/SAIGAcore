module application
  use iso_c_binding
  use saiga_complex_linalg
  implicit none
contains
  subroutine loss(op,m,n,a,b,y)
    integer,intent(in)::op,m,n
    complex(c_double_complex),intent(in)::a(256),b(256)
    real(c_double),intent(out)::y
    complex(c_double_complex)::q(256),u(256),v(256),c(256),x,w
    real(c_double)::s(32)
    integer::i,j,t,r,k
    y=0
    if(op==0)then
      call saiga_zmatmul(m,m,n,a,b,c)
      do i=1,m*m
        w=cmplx(.1d0+.013d0*(i-1),-.07d0+.009d0*(i-1),c_double)
        y=y+real(conjg(w)*c(i),c_double)
      end do
    else if(op==1)then
      call saiga_zqr_q(m,n,a,q)
      do i=1,m*n
        w=cmplx(.1d0+.013d0*(i-1),-.07d0+.009d0*(i-1),c_double)
        y=y+real(conjg(w)*q(i),c_double)
      end do
    else
      r=min(m,n)
      if(op==3)then
        call saiga_zqr_q(m,n,a,q)
        do j=1,n
          do i=1,n
            x=0
            do t=1,m
              x=x+conjg(q(t+m*(i-1)))*a(t+m*(j-1))
            end do
            c(i+n*(j-1))=x
          end do
        end do
        call saiga_zsvd(n,n,c,u,s,v)
        call saiga_zmatmul(m,r,n,q,u,c)
        u(1:m*r)=c(1:m*r)
      else
        call saiga_zsvd(m,n,a,u,s,v)
      end if
      k=max(1,r-1)
      do j=1,n
        do i=1,m
          x=0
          do t=1,k
            x=x+u(i+m*(t-1))*sqrt(s(t))*v(t+r*(j-1))
          end do
          w=cmplx(.1d0+.013d0*(i-1+m*(j-1)),-.07d0+.009d0*(i-1+m*(j-1)),c_double)
          y=y+real(conjg(w)*x,c_double)
        end do
      end do
    end if
  end subroutine
end module
