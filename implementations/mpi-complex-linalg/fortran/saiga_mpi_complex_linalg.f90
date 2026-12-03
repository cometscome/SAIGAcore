module saiga_mpi_complex_linalg
 use iso_c_binding
 implicit none
 interface
  subroutine raw_apply(h,a,b,u,s,v) bind(C,name="saiga_mpi_apply")
   import c_int64_t,c_double_complex,c_double
   integer(c_int64_t),value::h
   complex(c_double_complex),intent(in)::a(*),b(*)
   complex(c_double_complex),intent(inout)::u(*),v(*)
   real(c_double),intent(inout)::s(*)
  end subroutine
  subroutine raw_sum(h,x,y) bind(C,name="saiga_mpi_sum")
   import c_int64_t,c_double
   integer(c_int64_t),value::h
   real(c_double),intent(in)::x
   real(c_double),intent(out)::y
  end subroutine
  subroutine integer_marker(h,nbytes) bind(C,name="__enzyme_integer")
   import c_int64_t,c_size_t
   integer(c_int64_t),intent(in)::h
   integer(c_size_t),value::nbytes
  end subroutine
 end interface
contains
 subroutine saiga_mpi_apply(h,a,b,u,s,v)
  integer(c_int64_t),value::h
  complex(c_double_complex),intent(in)::a(*),b(*)
  complex(c_double_complex),intent(inout)::u(*),v(*)
  real(c_double),intent(inout)::s(*)
  ! Annotate only this integer scalar, never the whole mixed metadata object.
  call integer_marker(h,8_c_size_t)
  call raw_apply(h,a,b,u,s,v)
 end subroutine
 subroutine saiga_mpi_sum(h,x,y)
  integer(c_int64_t),value::h
  real(c_double),intent(in)::x
  real(c_double),intent(out)::y
  call integer_marker(h,8_c_size_t)
  call raw_sum(h,x,y)
 end subroutine
end module
