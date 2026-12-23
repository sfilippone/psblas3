!
!                Parallel Sparse BLAS  version 3.9.0
!      (C) Copyright 2006-2026
!        Salvatore Filippone
!        Alfredo Buttari
!      (c) Copyright 2027
!        Salvatore Filippone
!        Fabio Durastante
!
!    Redistribution and use in source and binary forms, with or without
!    modification, are permitted provided that the following conditions
!    are met:
!      1. Redistributions of source code must retain the above copyright
!         notice, this list of conditions and the following disclaimer.
!      2. Redistributions in binary form must reproduce the above copyright
!         notice, this list of conditions, and the following disclaimer in the
!         documentation and/or other materials provided with the distribution.
!      3. The name of the PSBLAS group or the names of its contributors may
!         not be used to endorse or promote products derived from this
!         software without specific prior written permission.
!
!    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!    ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!    TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!    PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE PSBLAS GROUP OR ITS CONTRIBUTORS
!    BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!    POSSIBILITY OF SUCH DAMAGE.
!
!
!
! 
submodule (psb_zkrylov_mod) psb_zkrylov_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : psb_geaxpby, psb_gedot, psb_genrm2, psb_max, psb_spmm, psb_success_, psb_toupper, &
    psb_err_alloc_dealloc_, psb_err_invalid_input_, psb_err_invalid_vect_state_, &
    psb_err_invalid_a_and_cd_state_, psb_err_invalid_matrix_sizes_
  implicit none

contains
  module procedure psb_z_init_polynomial_krylov
    integer(psb_ipk_) :: capacity, nrow, cleanup_info
    real(psb_dpk_) :: tolerance, norm
    logical :: symmetric
    character :: op

    info = psb_err_invalid_a_and_cd_state_
    if (.not. associated(desc)) return
    if (.not. desc%is_asb()) return
    if (associated(a)) then
      if (a%is_asb()) info = psb_success_
    end if
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return

    if (desc%get_global_rows() < 1 .or. desc%get_global_rows() /= desc%get_global_cols()) then
      info = psb_err_invalid_matrix_sizes_
      return
    end if

    capacity = int(min(8_psb_lpk_, desc%get_global_rows()), psb_ipk_)
    if (present(maxdim)) capacity = maxdim
    tolerance = epsilon(1.0_psb_dpk_)
    if (present(tol)) tolerance = tol
    symmetric = .false.
    if (present(issym)) symmetric = issym
    op = 'N'
    if (present(trans)) op = psb_toupper(trans)
    if (op /= 'N' .and. op /= 'T' .and. op /= 'C') info = psb_err_invalid_input_
    if (capacity < 1 .or. .not. ieee_is_finite(tolerance)) then
      info = psb_err_invalid_input_
    else if (tolerance < 0.0_psb_dpk_ .or. tolerance > 1.0_psb_dpk_) then
      info = psb_err_invalid_input_
    end if

    nrow = desc%get_local_rows()
    if (associated(v0)) then
      if (.not. v0%is_asb() .or. v0%get_nrows() < nrow) info = psb_err_invalid_vect_state_
    else
      info = psb_err_invalid_vect_state_
    end if
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return

    norm = psb_genrm2(v0, desc, info)
    if (info /= psb_success_) return
    if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
      info = psb_err_invalid_input_
      return
    end if

    call space%free(info)
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return

    space%desc => desc
    space%a => a
    space%v0 => v0
    call resize(space, capacity, info)
    if (info == psb_success_) then
      space%tol = tolerance
      space%issym = symmetric
      space%trans = op
      space%beta = norm
      space%V%v(1:nrow,1) = v0%get_vect(nrow) / norm
      call project_last_column(space, 1_psb_ipk_, info)
    end if
    if (info /= psb_success_) call space%free(cleanup_info)
  end procedure

  module procedure psb_z_expand_v_polynomial_krylov
    call space%expand_dv(1_psb_ipk_, info)
  end procedure

  module procedure psb_z_expand_dv_polynomial_krylov
    integer(psb_ipk_) :: i, j

    info = psb_err_invalid_input_
    if (space%size == 0 .or. d < 0) return
    info = psb_success_
    do i = 1, d
      if (space%breakdown) exit
      if (space%size == space%maxdim) then
        call space%reallocate(info)
        if (info /= psb_success_) return
      end if
      j = space%size + 1
      space%V%v(:,j) = space%residual / space%residual_norm
      call project_last_column(space, j, info)
      if (info /= psb_success_) return
    end do
  end procedure

  module procedure psb_z_reorth_polynomial_krylov
    integer(psb_ipk_) :: m, ncol, i, j
    complex(psb_dpk_), allocatable :: basis(:,:), projection(:,:), w(:), work(:)
    real(psb_dpk_) :: norm, scale

    info = psb_err_invalid_input_
    m = space%size
    if (m == 0) return

    ncol = space%desc%get_local_cols()
    allocate(basis(ncol,m), projection(m,m), w(ncol), work(2_psb_lpk_*ncol), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    basis = space%V%v(:,1:m)

    do j = 1, m
      w = basis(:,j)
      call orthogonalize(w, basis(:,1:j-1), space%desc, info)
      if (info /= psb_success_) return
      norm = psb_genrm2(w, space%desc, info)
      if (info /= psb_success_) return
      if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
        info = psb_err_invalid_input_
        return
      end if
      basis(:,j) = w / norm
    end do

    do j = 1, m
      w = zzero
      call psb_spmm(zone, space%a, basis(:,j), zzero, w, space%desc, info, trans=space%trans, work=work)
      if (info /= psb_success_) return
      do i = 1, m
        projection(i,j) = psb_gedot(basis(:,i), w, space%desc, info)
        if (info /= psb_success_) return
      end do
    end do

    ! The final product op(A)*q_m supplies the restart direction for expansion.
    scale = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) return
    call orthogonalize(w, basis, space%desc, info)
    if (info /= psb_success_) return
    call save_residual(space, m, w, scale, info)
    if (info /= psb_success_) return

    if (space%issym) projection = 0.5_psb_dpk_ * projection + &
      0.5_psb_dpk_ * transpose(conjg(projection))
    space%V%v(:,1:m) = basis
    space%H(1:m,1:m) = projection
  end procedure

  module procedure psb_z_squeeze_polynomial_krylov
    info = psb_success_
    if (space%size > 0) call resize(space, space%size, info)
  end procedure

  module procedure psb_z_reallocate_polynomial_krylov
    info = psb_err_invalid_input_
    if (space%size == 0 .or. space%maxdim > huge(space%maxdim)/2) return
    call resize(space, 2*space%maxdim, info)
  end procedure

  module procedure psb_z_polynomial_krylov_residual_norm
    norm = space%residual_norm
  end procedure

  module procedure psb_z_free_polynomial_krylov
    nullify(space%a, space%v0, space%desc)
    call space%V%free(info)
    if (allocated(space%H)) deallocate(space%H)
    if (allocated(space%residual)) deallocate(space%residual)
    space%size = 0
    space%maxdim = 0
    space%beta = 0.0_psb_dpk_
    space%tol = epsilon(1.0_psb_dpk_)
    space%residual_norm = 0.0_psb_dpk_
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
  end procedure

  subroutine resize(space, capacity, info)
    class(psb_z_polynomial_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: basis(:,:), projection(:,:)
    integer(psb_ipk_) :: m

    info = psb_success_
    if (capacity == space%maxdim) return
    allocate(basis(space%desc%get_local_cols(),capacity), projection(capacity,capacity), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return

    basis = zzero
    projection = zzero
    m = space%size
    if (m > 0) then
      basis(:,1:m) = space%V%v(:,1:m)
      projection(1:m,1:m) = space%H(1:m,1:m)
    end if
    call move_alloc(basis, space%V%v)
    call space%V%set_asb()
    call move_alloc(projection, space%H)
    space%maxdim = capacity
  end subroutine resize

  subroutine project_last_column(space, j, info)
    class(psb_z_polynomial_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in) :: j
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: w(:), work(:), h(:)
    real(psb_dpk_) :: scale, previous_norm
    integer(psb_ipk_) :: ncol

    ncol = space%desc%get_local_cols()
    allocate(w(ncol), work(2_psb_lpk_*ncol), h(j), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return

    w = zzero
    call psb_spmm(zone, space%a, space%V%v(:,j), zzero, w, space%desc, info, trans=space%trans, work=work)
    if (info /= psb_success_) return
    scale = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) return

    previous_norm = space%residual_norm
    h = zzero
    if (space%issym) then
      ! Lanczos uses the current and preceding basis vectors only.
      if (j > 1) then
        h(j-1) = previous_norm
        call psb_geaxpby(-h(j-1), space%V%v(:,j-1), zone, w, space%desc, info)
        if (info /= psb_success_) return
      end if
      h(j) = real(psb_gedot(space%V%v(:,j), w, space%desc, info), kind=psb_dpk_)
      if (info /= psb_success_) return
      call psb_geaxpby(-h(j), space%V%v(:,j), zone, w, space%desc, info)
      if (info /= psb_success_) return
    else
      call orthogonalize(w, space%V%v(:,1:j), space%desc, info, h)
      if (info /= psb_success_) return
    end if

    call save_residual(space, j, w, scale, info)
    if (info /= psb_success_) return
    space%H(1:j,j) = h
    if (j > 1) space%H(j,j-1) = previous_norm
    space%size = j
  end subroutine project_last_column

  subroutine orthogonalize(w, basis, desc, info, h)
    complex(psb_dpk_), intent(inout) :: w(:)
    complex(psb_dpk_), intent(in) :: basis(:,:)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), optional, intent(out) :: h(:)
    complex(psb_dpk_) :: coeff
    integer(psb_ipk_) :: pass, i, nrow

    info = psb_success_
    if (present(h)) h = zzero
    nrow = desc%get_local_rows()
    ! Two passes of modified Gram-Schmidt reduce loss of orthogonality.
    do pass = 1, 2
      do i = 1, size(basis,2,kind=psb_ipk_)
        coeff = psb_gedot(basis(:,i), w, desc, info)
        if (info /= psb_success_) return
        call psb_geaxpby(-coeff, basis(:,i), zone, w, desc, info)
        if (info /= psb_success_) return
        if (present(h)) h(i) = h(i) + coeff
      end do
    end do
    w(nrow+1:) = zzero
  end subroutine orthogonalize

  subroutine save_residual(space, j, w, scale, info)
    class(psb_z_polynomial_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in) :: j
    complex(psb_dpk_), intent(inout), allocatable :: w(:)
    real(psb_dpk_), intent(in) :: scale
    integer(psb_ipk_), intent(out) :: info
    real(psb_dpk_) :: norm

    w(space%desc%get_local_rows()+1:) = zzero
    norm = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) return
    if (.not. ieee_is_finite(norm) .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      return
    end if
    call move_alloc(w, space%residual)
    space%residual_norm = norm
    space%breakdown = norm <= space%tol*scale .or. j >= space%desc%get_global_rows()
  end subroutine save_residual

  subroutine check_allocation(desc, info)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(inout) :: info

    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
  end subroutine check_allocation
end submodule psb_zkrylov_impl
