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
submodule (psb_zkrylov_mod) psb_zblockkrylov_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : psb_csmm, psb_spmm, psb_success_, psb_toupper, &
    psb_err_alloc_dealloc_, psb_err_invalid_input_, &
    psb_err_invalid_a_and_cd_state_, psb_err_invalid_matrix_sizes_, psb_err_invalid_mvect_size_, &
    psb_err_invalid_mvect_state_, psb_gedots, psb_genrm2s, psb_geqr, psb_mpk_, &
    psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_errpush, psb_err_from_subroutine_, psb_error_handler
  use psb_z_base_multivect_mod, only : psb_z_qr_check_rank
  implicit none
  external :: zgemm

contains
  module procedure psb_z_init_polynomial_blockkrylov
    class(psb_z_base_multivect_type), pointer :: start

    start => v0
    call init_block(space, a, start, desc, info, maxdim, tol, issym, trans, &
      'psb_z_init_polynomial_blockkrylov')
  end procedure

  module procedure psb_z_init_mvect_polynomial_blockkrylov
    class(psb_z_base_multivect_type), pointer :: start

    nullify(start)
    if (associated(v0)) then
      if (allocated(v0%v)) start => v0%v
    end if
    call init_block(space, a, start, desc, info, maxdim, tol, issym, trans, &
      'psb_z_init_mvect_polynomial_blockkrylov')
  end procedure

  subroutine init_block(space, a, v0, desc, info, maxdim, tol, issym, trans, name)
    class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
    type(psb_zspmat_type), pointer, intent(in) :: a
    class(psb_z_base_multivect_type), pointer, intent(in) :: v0
    type(psb_desc_type), pointer, intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_), optional, intent(in) :: maxdim
    real(psb_dpk_), optional, intent(in) :: tol
    logical, optional, intent(in) :: issym
    character, optional, intent(in) :: trans
    character(len=*), intent(in) :: name
    integer(psb_ipk_) :: b, capacity, nr, nc, cleanup_info
    integer(psb_epk_) :: work_size
    real(psb_dpk_) :: tolerance
    character :: op
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(desc)) ctxt = desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (.not. associated(desc) .or. .not. associated(a)) then
      info = psb_err_invalid_a_and_cd_state_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (.not. desc%is_asb() .or. .not. a%is_asb()) then
      info = psb_err_invalid_a_and_cd_state_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (desc%get_global_rows() /= desc%get_global_cols()) then
      info = psb_err_invalid_matrix_sizes_
      call psb_errpush(info, name)
      goto 9999
    end if

    nr = desc%get_local_rows()
    nc = desc%get_local_cols()
    b = 0
    if (associated(v0)) then
      if (v0%is_asb() .and. v0%get_nrows() >= nr) b = v0%get_ncols()
    end if
    if (b < 1 .or. b > desc%get_global_rows()) then
      info = psb_err_invalid_mvect_size_
      call psb_errpush(info, name, a_err='Invalid starting block', i_err=[b])
      goto 9999
    end if

    capacity = min(8_psb_ipk_, block_limit(desc, b))
    if (present(maxdim)) capacity = min(maxdim, block_limit(desc, b))
    tolerance = epsilon(1.0_psb_dpk_)
    if (present(tol)) tolerance = tol
    op = 'N'
    if (present(trans)) op = psb_toupper(trans)
    if ((op /= 'N' .and. op /= 'T' .and. op /= 'C') .or. capacity < 1 .or. &
        .not. ieee_is_finite(tolerance)) then
      info = psb_err_invalid_input_
    else if (tolerance < 0.0_psb_dpk_ .or. tolerance > 1.0_psb_dpk_) then
      info = psb_err_invalid_input_
    end if
    if (info /= psb_success_) then
      call psb_errpush(info, name)
      goto 9999
    end if

    call space%free(info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%free')
      goto 9999
    end if
    space%desc => desc
    space%a => a
    space%v0 => v0
    space%bsize = b
    space%tol = tolerance
    space%trans = op
    if (present(issym)) space%issym = issym

    work_size = merge(int(nr,psb_epk_), 2_psb_epk_*nc, op == 'N')
    call allocate_comm_work(desc, b, work_size, space%comm_work, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='allocate_comm_work')
      goto 9998
    end if
    call resize_blocks(space, capacity, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize_blocks')
      goto 9998
    end if
    allocate(space%beta(b,b), space%next_basis(nc,b), stat=info)
    if (info == psb_success_) allocate(psb_z_base_multivect_type :: space%qr_buffer%v, stat=info)
    if (info == psb_success_ .and. op /= 'N') allocate(space%transpose_input(nc,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9998
    end if

    if (v0%is_dev()) call v0%sync()
    space%next_basis = zzero
    space%next_basis(1:nr,:) = v0%v(1:nr,:)
    call block_qr(space%next_basis, space%beta, desc, space%qr_buffer, space%comm_work, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geqr')
      goto 9998
    end if
    call append_block(space, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='append_block')
      goto 9998
    end if

    call psb_erractionrestore(err_act)
    return

9998 call space%free(cleanup_info)
9999 call psb_error_handler(ctxt, err_act)
    return
  end subroutine init_block

  module procedure psb_z_expand_v_polynomial_blockkrylov
    call space%expand_dv(1_psb_ipk_, info)
  end procedure

  module procedure psb_z_expand_dv_polynomial_blockkrylov
    integer(psb_ipk_) :: i
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_expand_dv_polynomial_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size == 0 .or. d < 0) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    do i = 1, d
      if (space%breakdown) exit
      if (space%size == space%maxdim) then
        call space%reallocate(info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='space%reallocate')
          goto 9999
        end if
      end if
      call append_block(space, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='append_block')
        goto 9999
      end if
    end do

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_reorth_polynomial_blockkrylov
    type(psb_z_base_multivect_type), allocatable :: basis(:)
    complex(psb_dpk_), allocatable :: q(:,:), r(:,:), h(:,:), w(:,:), next(:,:), coupling(:,:), block(:,:)
    integer(psb_ipk_) :: b, m, n, nc, i, j, lo, hi, first
    integer(psb_mpk_) :: blas_b
    real(psb_dpk_) :: residual_norm
    logical :: breakdown
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reorth_polynomial_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size == 0) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    b = space%bsize
    m = space%size
    n = m*b
    nc = space%desc%get_local_cols()
    allocate(basis(m), q(nc,n), r(n,n), h(n,n), w(nc,b), block(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    do j = 1, m
      q(:,(j-1)*b+1:j*b) = space%V(j)%v
    end do
    call block_qr(q, r, space%desc, space%qr_buffer, space%comm_work, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geqr')
      goto 9999
    end if
    do j = 1, m
      allocate(basis(j)%v(nc,b), stat=info)
      if (info /= psb_success_) then
        info = psb_err_alloc_dealloc_
        call psb_errpush(info, name)
        goto 9999
      end if
      basis(j)%v = q(:,(j-1)*b+1:j*b)
    end do
    deallocate(q)

    do j = 1, m-1
      call block_product(space, basis(j)%v, w, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='block_product')
        goto 9999
      end if
      first = (j-1)*b+1
      do i = 1, m
        lo = (i-1)*b+1
        hi = i*b
        call psb_gedots(block, basis(i)%v, w, space%desc)
        h(lo:hi,first:j*b) = block
      end do
    end do
    call project_block(space, basis, m, .false., h(:,n-b+1:n), next, coupling, residual_norm, breakdown, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='project_block')
      goto 9999
    end if
    if (space%issym) h = 0.5_psb_dpk_*h + 0.5_psb_dpk_*transpose(conjg(h))

    do j = 1, m
      call move_alloc(basis(j)%v, space%V(j)%v)
    end do
    space%H(1:n,1:n) = h
    blas_b = int(b,psb_mpk_)
    call zgemm('N', 'N', blas_b, blas_b, blas_b, zone, r, size(r,1,kind=psb_mpk_), &
      space%beta, blas_b, zzero, block, blas_b)
    call move_alloc(block, space%beta)
    call move_alloc(next, space%next_basis)
    call move_alloc(coupling, space%coupling)
    space%residual_norm = residual_norm
    space%breakdown = breakdown

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_squeeze_polynomial_blockkrylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_squeeze_polynomial_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size > 0) call resize_blocks(space, space%size, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize_blocks')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_reallocate_polynomial_blockkrylov
    integer(psb_ipk_) :: capacity
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reallocate_polynomial_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size == 0) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    capacity = space%maxdim + min(space%maxdim, block_limit(space%desc, space%bsize)-space%maxdim)
    call resize_blocks(space, capacity, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize_blocks')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_polynomial_blockkrylov_residual_norm
    complex(psb_dpk_), allocatable :: product(:,:)
    integer(psb_mpk_) :: b, width
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: info, err_act
    character(len=*), parameter :: name = 'psb_z_polynomial_blockkrylov_residual_norm'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if
    norm = space%residual_norm
    if (present(weights) .and. norm /= 0.0_psb_dpk_) then
      b = int(space%bsize,psb_mpk_)
      if (size(weights,1) /= b) then
        info = psb_err_invalid_matrix_sizes_
        call psb_errpush(info, name)
        goto 9999
      end if
      width = size(weights,2,kind=psb_mpk_)
      norm = 0.0_psb_dpk_
      if (width > 0) then
        allocate(product(b,width), stat=info)
        if (info /= psb_success_) then
          info = psb_err_alloc_dealloc_
          call psb_errpush(info, name)
          goto 9999
        end if
        call zgemm('N', 'N', b, width, b, zone, space%coupling, b, weights, b, zzero, product, b)
        if (space%breakdown) then
          norm = sqrt(abs(real(sum(conjg(weights)*product),psb_dpk_)))
        else
          norm = norm2(abs(product))
        end if
      end if
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    norm = huge(1.0_psb_dpk_)
    return
  end procedure

  module procedure psb_z_free_polynomial_blockkrylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_free_polynomial_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()

    ! Release owned storage even when an earlier operation has failed.
    nullify(space%a, space%v0, space%desc)
    if (allocated(space%V)) deallocate(space%V)
    if (allocated(space%H)) deallocate(space%H)
    if (allocated(space%beta)) deallocate(space%beta)
    if (allocated(space%next_basis)) deallocate(space%next_basis)
    if (allocated(space%coupling)) deallocate(space%coupling)
    if (allocated(space%comm_work)) deallocate(space%comm_work)
    if (allocated(space%transpose_input)) deallocate(space%transpose_input)
    call space%qr_buffer%free(info)
    space%size = 0
    space%maxdim = 0
    space%bsize = 0
    space%tol = epsilon(1.0_psb_dpk_)
    space%residual_norm = 0.0_psb_dpk_
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%qr_buffer%free')
      goto 9999
    end if
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  function block_limit(desc, b) result(limit)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(in) :: b
    integer(psb_ipk_) :: limit

    limit = int(min(desc%get_global_rows()/b, int(huge(b)/b,psb_lpk_)),psb_ipk_)
  end function block_limit

  subroutine resize_blocks(space, capacity, info)
    class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    type(psb_z_base_multivect_type), allocatable :: basis(:)
    complex(psb_dpk_), allocatable :: h(:,:)
    integer(psb_ipk_) :: i, m, n
    character(len=*), parameter :: name = 'resize_blocks'

    info = psb_success_
    if (capacity == space%maxdim) return
    n = capacity*space%bsize
    allocate(basis(capacity), h(n,n), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    h = zzero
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
    class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: next(:,:), coupling(:,:)
    integer(psb_ipk_) :: j, b, lo, hi
    real(psb_dpk_) :: residual_norm
    logical :: breakdown
    character(len=*), parameter :: name = 'append_block'

    j = space%size+1
    b = space%bsize
    lo = (j-1)*b+1
    hi = j*b
    call move_alloc(space%next_basis, space%V(j)%v)
    call project_block(space, space%V, j, space%issym, space%H(1:hi,lo:hi), next, coupling, &
      residual_norm, breakdown, info)
    if (info /= psb_success_) then
      call move_alloc(space%V(j)%v, space%next_basis)
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='project_block')
      return
    end if

    call space%V(j)%set_asb()
    if (j > 1) space%H(lo:hi,lo-b:lo-1) = space%coupling
    call move_alloc(next, space%next_basis)
    call move_alloc(coupling, space%coupling)
    space%residual_norm = residual_norm
    space%breakdown = breakdown
    space%size = j
  end subroutine append_block

  subroutine project_block(space, basis, j, lanczos, coeff, w, r, norm, breakdown, info)
    class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
    type(psb_z_base_multivect_type), intent(in) :: basis(:)
    integer(psb_ipk_), intent(in) :: j
    logical, intent(in) :: lanczos
    complex(psb_dpk_), intent(out) :: coeff(:,:)
    complex(psb_dpk_), allocatable, intent(out) :: w(:,:), r(:,:)
    real(psb_dpk_), intent(out) :: norm
    logical, intent(out) :: breakdown
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: dot(:,:)
    real(psb_dpk_) :: scale
    integer(psb_ipk_) :: b, nr, nc, i, lo, hi, pass
    integer(psb_mpk_) :: blas_b, blas_nr, ld
    logical :: has_r
    character(len=*), parameter :: name = 'project_block'

    b = space%bsize
    nc = space%desc%get_local_cols()
    blas_b = int(b,psb_mpk_)
    nr = space%desc%get_local_rows()
    blas_nr = int(nr,psb_mpk_)
    ld = max(1_psb_mpk_,int(nc,psb_mpk_))
    allocate(w(nc,b), dot(b,b), r(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call block_product(space, basis(j)%v, w, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='block_product')
      return
    end if
    call psb_genrm2s(scale, w, space%desc)
    coeff = zzero
    if (lanczos) then
      ! W = op(A) Q_j - Q_{j-1} B_{j-1}^* - Q_j H_jj.
      lo = (j-1)*b+1
      if (j > 1) then
        coeff(lo-b:lo-1,:) = transpose(conjg(space%coupling))
        if (nr > 0) call zgemm('N', 'C', blas_nr, blas_b, blas_b, -zone, basis(j-1)%v, ld, &
          space%coupling, blas_b, zone, w, ld)
      end if
      call psb_gedots(dot, basis(j)%v, w, space%desc)
      dot = 0.5_psb_dpk_*dot + 0.5_psb_dpk_*transpose(conjg(dot))
      coeff(lo:,:) = dot
      if (nr > 0) call zgemm('N', 'N', blas_nr, blas_b, blas_b, -zone, basis(j)%v, ld, dot, blas_b, zone, w, ld)
    else
      ! Two passes of block modified Gram-Schmidt build the Hessenberg column.
      do pass = 1, 2
        do i = 1, j
          lo = (i-1)*b+1
          hi = i*b
          call psb_gedots(dot, basis(i)%v, w, space%desc)
          coeff(lo:hi,:) = coeff(lo:hi,:) + dot
          if (nr > 0) call zgemm('N', 'N', blas_nr, blas_b, blas_b, -zone, basis(i)%v, ld, dot, blas_b, zone, w, ld)
        end do
      end do
    end if

    call psb_genrm2s(norm, w, space%desc)
    if (.not. ieee_is_finite(norm) .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      return
    end if
    breakdown = norm <= space%tol*scale .or. j >= block_limit(space%desc, b)
    has_r = .false.
    if (.not. breakdown) then
      ! Complete QR keeps numerical rank loss out of the PSBLAS error stack.
      call block_qr(w, r, space%desc, space%qr_buffer, space%comm_work, info, complete=.true.)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geqr')
        return
      end if
      has_r = .true.
      call psb_z_qr_check_rank(r, info)
      if (info == psb_err_invalid_mvect_state_) then
        breakdown = .true.
        info = psb_success_
      else if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_z_qr_check_rank')
        return
      end if
      if (.not. breakdown) breakdown = any([(abs(r(i,i)) <= space%tol*scale, i=1,b)])
    end if
    if (breakdown) then
      ! No next basis is needed. Retain the small Gram matrix even if W lost rank.
      if (has_r) then
        call zgemm('C', 'N', blas_b, blas_b, blas_b, zone, r, blas_b, r, blas_b, zzero, dot, blas_b)
      else
        call psb_gedots(dot, w, w, space%desc)
      end if
      call move_alloc(dot, r)
      deallocate(w)
    end if
  end subroutine project_block

  subroutine block_product(space, x, w, info)
    class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
    complex(psb_dpk_), intent(in) :: x(:,:)
    complex(psb_dpk_), intent(out) :: w(:,:)
    integer(psb_ipk_), intent(out) :: info
    character(len=*), parameter :: name = 'block_product'

    w = zzero
    if (space%trans == 'N') then
      ! QR has already exchanged the halo of x.
      call psb_csmm(zone, space%a, x, zzero, w, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_csmm')
        return
      end if
    else
      ! The transpose wrapper accumulates contributions from halo columns.
      ! It may temporarily change x when the descriptor has overlap.
      space%transpose_input(:,:) = x
      call psb_spmm(zone, space%a, space%transpose_input, zzero, w, space%desc, info, &
        trans=space%trans, work=space%comm_work)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_spmm')
        return
      end if
    end if
  end subroutine block_product

  subroutine block_qr(q, r, desc, x, work, info, complete)
    complex(psb_dpk_), allocatable, intent(inout) :: q(:,:)
    complex(psb_dpk_), intent(out) :: r(:,:)
    type(psb_desc_type), intent(in) :: desc
    type(psb_z_multivect_type), intent(inout) :: x
    complex(psb_dpk_), intent(inout) :: work(:)
    integer(psb_ipk_), intent(out) :: info
    logical, optional, intent(in) :: complete

    call move_alloc(q, x%v%v)
    call x%set_asb()
    call psb_geqr(x, r, desc, info, work=work, complete=complete)
    call move_alloc(x%v%v, q)
  end subroutine block_qr
end submodule psb_zblockkrylov_impl
