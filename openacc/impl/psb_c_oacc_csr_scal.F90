submodule (psb_c_oacc_csr_mat_mod) psb_c_oacc_csr_scal_impl
  use psb_base_mod
contains
  module subroutine psb_c_oacc_csr_scal(d, a, info, side)
    implicit none 
    class(psb_c_oacc_csr_sparse_mat), intent(inout) :: a
    complex(psb_spk_), intent(in)      :: d(:)
    integer(psb_ipk_), intent(out)  :: info
    character, intent(in), optional :: side

    integer(psb_ipk_)  :: err_act
    character(len=20)  :: name='scal'
    logical, parameter :: debug=.false.
    integer(psb_ipk_)  :: m, n, nz
    character(len=20)  :: side_

    info  = psb_success_
    call psb_erractionsave(err_act)
    if (a%is_host()) call a%sync()
    side_='V'
    if (present(side)) side_ = side
    m  = a%get_nrows()
    n  = a%get_ncols()
    nz = a%get_nzeros()
    call psb_c_oacc_csr_scal_inner(side_,m,n,nz,a%irp,a%ja,a%val,d)    

    call a%set_dev()

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(err_act)
    return

  end subroutine psb_c_oacc_csr_scal

  subroutine psb_c_oacc_csr_scal_inner(side,m,n,nz,irp,ja,val,d)
    implicit none 
    integer(psb_ipk_)  :: m,n,nz
    integer(psb_ipk_)  :: irp(:), ja(:)
    complex(psb_spk_)    :: d(:), val(:)
    character(len=*)  :: side
    integer(psb_ipk_) :: i,j
    
    if (side == 'L') then
      !$acc parallel loop present(irp,val, d)
      do i = 1, m
        do j = irp(i), irp(i+1) - 1
          val(j) = val(j) * d(i)
        end do
      end do
    else if (side == 'R') then
      !$acc parallel loop present(irp,ja,val, d)
      do i = 1, n
        do j = irp(i), irp(i+1) - 1
          val(j) = val(j) * d(ja(j))
        end do
      end do
    else
      !$acc parallel loop present(val, d)
      do i = 1, nz
        val(i) = val(i) * d(i)
      end do
    end if
  end subroutine psb_c_oacc_csr_scal_inner
  
end submodule psb_c_oacc_csr_scal_impl
