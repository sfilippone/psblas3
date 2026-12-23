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
submodule (psb_ckrylov_mod) psb_cblockkrylov_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : psb_max, psb_spmm, psb_success_, psb_toupper, &
    psb_err_alloc_dealloc_, psb_err_invalid_input_, &
    psb_err_invalid_a_and_cd_state_, psb_err_invalid_matrix_sizes_, psb_err_invalid_mvect_size_, &
    psb_err_invalid_mvect_state_, psb_gedots, psb_genrm2s, psb_geqr, psb_info, psb_min, psb_mpk_, psb_nrm2
  implicit none
  external :: cgemm

contains
  module procedure psb_c_init_polynomial_blockkrylov
    class(psb_c_base_multivect_type), pointer :: start

    start => v0
    call init_block(space, a, start, desc, info, maxdim, tol, issym, trans)
  end procedure

  module procedure psb_c_init_mvect_polynomial_blockkrylov
    class(psb_c_base_multivect_type), pointer :: start

    nullify(start)
    if (associated(v0)) then
      if (allocated(v0%v)) start => v0%v
    end if
    call init_block(space, a, start, desc, info, maxdim, tol, issym, trans)
  end procedure

  subroutine init_block(space, a, v0, desc, info, maxdim, tol, issym, trans)
    class(psb_c_polynomial_blockkrylov_type), intent(inout) :: space
    type(psb_cspmat_type), pointer, intent(in) :: a
    class(psb_c_base_multivect_type), pointer, intent(in) :: v0
    type(psb_desc_type), pointer, intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_), optional, intent(in) :: maxdim
    real(psb_spk_), optional, intent(in) :: tol
    logical, optional, intent(in) :: issym
    character, optional, intent(in) :: trans
    integer(psb_ipk_) :: b, min_b, capacity, nr, nc, cleanup_info
    real(psb_spk_) :: tolerance
    character :: op

    info = psb_err_invalid_a_and_cd_state_
    if (.not. associated(desc)) return
    if (.not. desc%is_asb()) return
    if (associated(a)) then
      if (a%is_asb()) info = psb_success_
    end if
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    if (desc%get_global_rows() /= desc%get_global_cols()) then
      info = psb_err_invalid_matrix_sizes_
      return
    end if

    nr = desc%get_local_rows()
    nc = desc%get_local_cols()
    b = 0
    if (associated(v0)) then
      if (v0%is_asb() .and. v0%get_nrows() >= nr) b = v0%get_ncols()
    end if
    min_b = b
    call psb_min(desc%get_context(), min_b)
    call psb_max(desc%get_context(), b)
    if (min_b /= b .or. b < 1 .or. b > desc%get_global_rows()) then
      info = psb_err_invalid_mvect_size_
      return
    end if

    capacity = min(8_psb_ipk_, block_limit(desc, b))
    if (present(maxdim)) capacity = min(maxdim, block_limit(desc, b))
    tolerance = epsilon(1.0_psb_spk_)
    if (present(tol)) tolerance = tol
    op = 'N'
    if (present(trans)) op = psb_toupper(trans)
    if (op /= 'N' .and. op /= 'T' .and. op /= 'C') info = psb_err_invalid_input_
    if (capacity < 1 .or. .not. ieee_is_finite(tolerance)) then
      info = psb_err_invalid_input_
    else if (tolerance < 0.0_psb_spk_ .or. tolerance > 1.0_psb_spk_) then
      info = psb_err_invalid_input_
    end if
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return

    call space%free(info)
    space%desc => desc
    space%a => a
    space%v0 => v0
    space%bsize = b
    space%tol = tolerance
    space%trans = op
    if (present(issym)) space%issym = issym

    call resize_blocks(space, capacity, info)
    if (info == psb_success_) then
      allocate(space%beta(b,b), space%next_basis(nc,b), stat=info)
      call check_allocation(desc, info)
    end if
    if (info == psb_success_) then
      if (v0%is_dev()) call v0%sync()
      space%next_basis = czero
      space%next_basis(1:nr,:) = v0%v(1:nr,:)
      call block_qr(space%next_basis, space%beta, desc, info)
    end if
    if (info == psb_success_) call append_block(space, info)
    if (info /= psb_success_) call space%free(cleanup_info)
  end subroutine init_block

  module procedure psb_c_expand_v_polynomial_blockkrylov
    call space%expand_dv(1_psb_ipk_, info)
  end procedure

  module procedure psb_c_expand_dv_polynomial_blockkrylov
    integer(psb_ipk_) :: i

    info = psb_err_invalid_input_
    if (space%size == 0 .or. d < 0) return
    info = psb_success_
    do i = 1, d
      if (space%breakdown) exit
      if (space%size == space%maxdim) then
        call space%reallocate(info)
        if (info /= psb_success_) return
      end if
      call append_block(space, info)
      if (info /= psb_success_) return
    end do
  end procedure

  module procedure psb_c_reorth_polynomial_blockkrylov
    type(psb_c_base_multivect_type), allocatable :: basis(:)
    complex(psb_spk_), allocatable :: q(:,:), r(:,:), h(:,:), w(:,:), next(:,:), coupling(:,:), block(:,:)
    integer(psb_ipk_) :: b, m, n, nc, i, j, lo, hi, first
    integer(psb_mpk_) :: blas_b
    real(psb_spk_) :: residual_norm
    logical :: breakdown

    info = psb_err_invalid_input_
    if (space%size == 0) return
    b = space%bsize
    m = space%size
    n = m*b
    nc = space%desc%get_local_cols()
    allocate(basis(m), q(nc,n), r(n,n), h(n,n), w(nc,b), block(b,b), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    do j = 1, m
      q(:,(j-1)*b+1:j*b) = space%V(j)%v
    end do
    call block_qr(q, r, space%desc, info)
    if (info /= psb_success_) return
    do j = 1, m
      allocate(basis(j)%v(nc,b), stat=info)
      call check_allocation(space%desc, info)
      if (info /= psb_success_) return
      basis(j)%v = q(:,(j-1)*b+1:j*b)
    end do
    deallocate(q)

    do j = 1, m-1
      call block_product(space, basis(j)%v, w, info)
      if (info /= psb_success_) return
      first = (j-1)*b+1
      do i = 1, m
        lo = (i-1)*b+1
        hi = i*b
        call psb_gedots(block, basis(i)%v, w, space%desc)
        h(lo:hi,first:j*b) = block
      end do
    end do
    call project_block(space, basis, m, .false., h(:,n-b+1:n), next, coupling, residual_norm, breakdown, info)
    if (info /= psb_success_) return
    if (space%issym) h = 0.5_psb_spk_*h + 0.5_psb_spk_*transpose(conjg(h))

    do j = 1, m
      call move_alloc(basis(j)%v, space%V(j)%v)
    end do
    space%H(1:n,1:n) = h
    blas_b = int(b,psb_mpk_)
    call cgemm('N', 'N', blas_b, blas_b, blas_b, cone, r, size(r,1,kind=psb_mpk_), &
      space%beta, blas_b, czero, block, blas_b)
    call move_alloc(block, space%beta)
    call move_alloc(next, space%next_basis)
    call move_alloc(coupling, space%coupling)
    space%residual_norm = residual_norm
    space%breakdown = breakdown
  end procedure

  module procedure psb_c_squeeze_polynomial_blockkrylov
    info = psb_success_
    if (space%size > 0) call resize_blocks(space, space%size, info)
  end procedure

  module procedure psb_c_reallocate_polynomial_blockkrylov
    integer(psb_ipk_) :: capacity

    info = psb_err_invalid_input_
    if (space%size == 0) return
    capacity = space%maxdim + min(space%maxdim, block_limit(space%desc, space%bsize)-space%maxdim)
    call resize_blocks(space, capacity, info)
  end procedure

  module procedure psb_c_polynomial_blockkrylov_residual_norm
    complex(psb_spk_), allocatable :: product(:,:)
    real(psb_spk_) :: column_norm
    integer(psb_mpk_) :: b, width, nc, j

    norm = space%residual_norm
    if (.not. present(weights)) return
    if (norm == 0.0_psb_spk_) return
    b = int(space%bsize,psb_mpk_)
    width = size(weights,2,kind=psb_mpk_)
    norm = 0.0_psb_spk_
    if (width == 0) return
    if (allocated(space%coupling)) then
      allocate(product(b,width))
      call cgemm('N', 'N', b, width, b, cone, space%coupling, b, weights, b, czero, product, b)
      norm = norm2(abs(product))
    else
      ! At breakdown without a QR factor, use the unresolved residual directly.
      if (space%desc%get_local_rows() > 0) then
        nc = size(space%next_basis,1,kind=psb_mpk_)
        allocate(product(nc,1))
        do j = 1, width
          call cgemm('N', 'N', nc, 1_psb_mpk_, b, cone, space%next_basis, nc, &
            weights(:,j:j), b, czero, product, nc)
          call psb_genrm2s(column_norm, product, space%desc, global=.false.)
          norm = hypot(norm, column_norm)
        end do
      end if
      call psb_nrm2(space%desc%get_context(), norm)
    end if
  end procedure

  module procedure psb_c_free_polynomial_blockkrylov
    nullify(space%a, space%v0, space%desc)
    if (allocated(space%V)) deallocate(space%V)
    if (allocated(space%H)) deallocate(space%H)
    if (allocated(space%beta)) deallocate(space%beta)
    if (allocated(space%next_basis)) deallocate(space%next_basis)
    if (allocated(space%coupling)) deallocate(space%coupling)
    space%size = 0
    space%maxdim = 0
    space%bsize = 0
    space%tol = epsilon(1.0_psb_spk_)
    space%residual_norm = 0.0_psb_spk_
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
    info = psb_success_
  end procedure

  function block_limit(desc, b) result(limit)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(in) :: b
    integer(psb_ipk_) :: limit

    limit = int(min(desc%get_global_rows()/b, int(huge(b)/b,psb_lpk_)),psb_ipk_)
  end function block_limit

  subroutine resize_blocks(space, capacity, info)
    class(psb_c_polynomial_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    type(psb_c_base_multivect_type), allocatable :: basis(:)
    complex(psb_spk_), allocatable :: h(:,:)
    integer(psb_ipk_) :: i, m, n

    info = psb_success_
    if (capacity == space%maxdim) return
    n = capacity*space%bsize
    allocate(basis(capacity), h(n,n), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    h = czero
    m = space%size*space%bsize
    if (m > 0) h(1:m,1:m) = space%H(1:m,1:m)
    do i = 1, space%size
      call move_alloc(space%V(i)%v, basis(i)%v)
      call basis(i)%set_asb()
    end do
    call move_alloc(basis, space%V)
    call move_alloc(h, space%H)
    space%maxdim = capacity
  end subroutine resize_blocks

  subroutine append_block(space, info)
    class(psb_c_polynomial_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable :: coeff(:,:), next(:,:), coupling(:,:)
    integer(psb_ipk_) :: j, b, lo, hi
    real(psb_spk_) :: residual_norm
    logical :: breakdown

    j = space%size+1
    b = space%bsize
    lo = (j-1)*b+1
    hi = j*b
    allocate(coeff(hi,b), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    call move_alloc(space%next_basis, space%V(j)%v)
    call project_block(space, space%V, j, space%issym, coeff, next, coupling, residual_norm, breakdown, info)
    if (info /= psb_success_) then
      call move_alloc(space%V(j)%v, space%next_basis)
      return
    end if

    call space%V(j)%set_asb()
    space%H(1:hi,lo:hi) = coeff
    if (j > 1) space%H(lo:hi,lo-b:lo-1) = space%coupling
    call move_alloc(next, space%next_basis)
    call move_alloc(coupling, space%coupling)
    space%residual_norm = residual_norm
    space%breakdown = breakdown
    space%size = j
  end subroutine append_block

  subroutine project_block(space, basis, j, lanczos, coeff, w, r, norm, breakdown, info)
    class(psb_c_polynomial_blockkrylov_type), intent(in) :: space
    type(psb_c_base_multivect_type), intent(in) :: basis(:)
    integer(psb_ipk_), intent(in) :: j
    logical, intent(in) :: lanczos
    complex(psb_spk_), intent(out) :: coeff(:,:)
    complex(psb_spk_), allocatable, intent(out) :: w(:,:), r(:,:)
    real(psb_spk_), intent(out) :: norm
    logical, intent(out) :: breakdown
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable :: dot(:,:)
    real(psb_spk_) :: scale
    integer(psb_ipk_) :: b, nc, i, lo, hi, pass
    integer(psb_mpk_) :: blas_b, blas_nc, ld

    b = space%bsize
    nc = space%desc%get_local_cols()
    blas_b = int(b,psb_mpk_)
    blas_nc = int(nc,psb_mpk_)
    ld = max(1_psb_mpk_,blas_nc)
    allocate(w(nc,b), dot(b,b), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    call block_product(space, basis(j)%v, w, info)
    if (info /= psb_success_) return
    call psb_genrm2s(scale, w, space%desc)
    coeff = czero
    if (lanczos) then
      ! W = op(A) Q_j - Q_{j-1} B_{j-1}^* - Q_j H_jj.
      lo = (j-1)*b+1
      if (j > 1) then
        coeff(lo-b:lo-1,:) = transpose(conjg(space%coupling))
        call cgemm('N', 'C', blas_nc, blas_b, blas_b, -cone, basis(j-1)%v, ld, &
          space%coupling, blas_b, cone, w, ld)
      end if
      call psb_gedots(dot, basis(j)%v, w, space%desc)
      dot = 0.5_psb_spk_*dot + 0.5_psb_spk_*transpose(conjg(dot))
      coeff(lo:,:) = dot
      call cgemm('N', 'N', blas_nc, blas_b, blas_b, -cone, basis(j)%v, ld, dot, blas_b, cone, w, ld)
    else
      ! Two passes of block modified Gram-Schmidt build the Hessenberg column.
      do pass = 1, 2
        do i = 1, j
          lo = (i-1)*b+1
          hi = i*b
          call psb_gedots(dot, basis(i)%v, w, space%desc)
          coeff(lo:hi,:) = coeff(lo:hi,:) + dot
          call cgemm('N', 'N', blas_nc, blas_b, blas_b, -cone, basis(i)%v, ld, dot, blas_b, cone, w, ld)
        end do
      end do
    end if

    call psb_genrm2s(norm, w, space%desc)
    if (.not. ieee_is_finite(norm) .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      return
    end if
    breakdown = norm <= space%tol*scale .or. j >= block_limit(space%desc, b)
    if (.not. breakdown) then
      allocate(r(b,b), stat=info)
      call check_allocation(space%desc, info)
      if (info /= psb_success_) return
      call block_qr(w, r, space%desc, info)
      if (info == psb_err_invalid_mvect_state_) then
        deallocate(r)
        breakdown = .true.
        info = psb_success_
      end if
      if (info /= psb_success_) return
      if (.not. breakdown) breakdown = any([(abs(r(i,i)) <= space%tol*scale, i=1,b)])
    end if
  end subroutine project_block

  subroutine block_product(space, x, w, info)
    class(psb_c_polynomial_blockkrylov_type), intent(in) :: space
    complex(psb_spk_), intent(in) :: x(:,:)
    complex(psb_spk_), intent(out) :: w(:,:)
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable :: input(:,:), work(:)
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: nc

    nc = space%desc%get_local_cols()
    allocate(input(nc,space%bsize), work(max(1,2*nc)), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    input = x
    w = czero
    call psb_info(space%desc%get_context(), me, np)
    call psb_spmm(cone, space%a, input, czero, w, space%desc, info, &
      trans=space%trans, work=work, doswap=np > 1)
    call psb_max(space%desc%get_context(), info)
  end subroutine block_product

  subroutine block_qr(q, r, desc, info)
    complex(psb_spk_), allocatable, intent(inout) :: q(:,:)
    complex(psb_spk_), intent(out) :: r(:,:)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    type(psb_c_multivect_type) :: x

    allocate(psb_c_base_multivect_type :: x%v, stat=info)
    call check_allocation(desc, info)
    if (info /= psb_success_) return
    call move_alloc(q, x%v%v)
    call x%set_asb()
    call psb_geqr(x, r, desc, info)
    call move_alloc(x%v%v, q)
  end subroutine block_qr

  subroutine check_allocation(desc, info)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(inout) :: info

    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
  end subroutine check_allocation
end submodule psb_cblockkrylov_impl
