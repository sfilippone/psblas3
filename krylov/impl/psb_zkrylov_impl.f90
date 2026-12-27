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
  use psb_base_mod, only : psb_geaxpby, psb_gedot, psb_genrm2, psb_spmm, psb_success_, psb_toupper, &
    psb_mpk_, psb_info, psb_comm_halo_, psb_comm_ovr_, psb_comm_mov_, &
    psb_err_alloc_dealloc_, psb_err_invalid_input_, psb_err_invalid_vect_state_, &
    psb_err_invalid_a_and_cd_state_, psb_err_invalid_matrix_sizes_, psb_err_context_error_, &
    psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_errpush, psb_err_from_subroutine_, psb_error_handler
  implicit none

contains
  module procedure psb_z_init_polynomial_krylov
    integer(psb_ipk_) :: capacity, nrow, ncol, cleanup_info
    real(psb_dpk_) :: tolerance, norm
    logical :: symmetric
    character :: op
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_init_polynomial_krylov'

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
    if (desc%get_global_rows() < 1 .or. desc%get_global_rows() /= desc%get_global_cols()) then
      info = psb_err_invalid_matrix_sizes_
      call psb_errpush(info, name)
      goto 9999
    end if

    capacity = int(min(8_psb_lpk_, desc%get_global_rows()), psb_ipk_)
    if (present(maxdim)) capacity = maxdim
    tolerance = epsilon(1.0_psb_dpk_)
    if (present(tol)) tolerance = tol
    symmetric = .false.
    if (present(issym)) symmetric = issym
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

    nrow = desc%get_local_rows()
    if (.not. associated(v0)) then
      info = psb_err_invalid_vect_state_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (.not. v0%is_asb() .or. v0%get_nrows() < nrow) then
      info = psb_err_invalid_vect_state_
      call psb_errpush(info, name)
      goto 9999
    end if

    norm = psb_genrm2(v0, desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      goto 9999
    end if
    if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
      info = psb_err_invalid_input_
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
    ncol = desc%get_local_cols()
    call allocate_comm_work(desc, 1_psb_ipk_, 2_psb_epk_*ncol, space%comm_work, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='allocate_comm_work')
      goto 9998
    end if
    call resize(space, capacity, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize')
      goto 9998
    end if
    allocate(space%product(ncol), space%residual(ncol), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9998
    end if

    space%tol = tolerance
    space%issym = symmetric
    space%trans = op
    space%beta = norm
    space%V%v(1:nrow,1) = v0%get_vect(nrow) / norm
    call project_last_column(space, 1_psb_ipk_, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='project_last_column')
      goto 9998
    end if

    call psb_erractionrestore(err_act)
    return

9998 call space%free(cleanup_info)
9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_expand_v_polynomial_krylov
    call space%expand_dv(1_psb_ipk_, info)
  end procedure

  module procedure psb_z_expand_dv_polynomial_krylov
    integer(psb_ipk_) :: i, j
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_expand_dv_polynomial_krylov'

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
      j = space%size + 1
      space%V%v(:,j) = space%residual / space%residual_norm
      call project_last_column(space, j, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='project_last_column')
        goto 9999
      end if
    end do

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_reorth_polynomial_krylov
    integer(psb_ipk_) :: m, ncol, i, j
    complex(psb_dpk_), allocatable :: basis(:,:), projection(:,:), w(:)
    real(psb_dpk_) :: norm, scale
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reorth_polynomial_krylov'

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
    m = space%size
    ncol = space%desc%get_local_cols()
    allocate(basis(ncol,m), projection(m,m), w(ncol), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    basis = space%V%v(:,1:m)

    do j = 1, m
      w = basis(:,j)
      call orthogonalize(w, basis(:,1:j-1), space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='orthogonalize')
        goto 9999
      end if
      norm = psb_genrm2(w, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        goto 9999
      end if
      if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
        info = psb_err_invalid_input_
        call psb_errpush(info, name)
        goto 9999
      end if
      basis(:,j) = w / norm
    end do

    do j = 1, m
      w = zzero
      call psb_spmm(zone, space%a, basis(:,j), zzero, w, space%desc, info, trans=space%trans, work=space%comm_work)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_spmm')
        goto 9999
      end if
      do i = 1, m
        projection(i,j) = psb_gedot(basis(:,i), w, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedot')
          goto 9999
        end if
      end do
    end do

    ! The final product op(A)*q_m supplies the restart direction for expansion.
    scale = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      goto 9999
    end if
    call orthogonalize(w, basis, space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='orthogonalize')
      goto 9999
    end if
    call save_residual(space, m, w, scale, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='save_residual')
      goto 9999
    end if

    if (space%issym) projection = 0.5_psb_dpk_ * projection + &
      0.5_psb_dpk_ * transpose(conjg(projection))
    space%V%v(:,1:m) = basis
    space%H(1:m,1:m) = projection

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_squeeze_polynomial_krylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_squeeze_polynomial_krylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size > 0) call resize(space, space%size, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_reallocate_polynomial_krylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reallocate_polynomial_krylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (space%size == 0 .or. space%maxdim > huge(space%maxdim)/2) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    call resize(space, 2*space%maxdim, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='resize')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_polynomial_krylov_residual_norm
    norm = space%residual_norm
  end procedure

  module procedure psb_z_free_polynomial_krylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_free_polynomial_krylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()

    ! Release owned storage even when an earlier operation has failed.
    nullify(space%a, space%v0, space%desc)
    call space%V%free(info)
    if (allocated(space%H)) deallocate(space%H)
    if (allocated(space%residual)) deallocate(space%residual)
    if (allocated(space%product)) deallocate(space%product)
    if (allocated(space%comm_work)) deallocate(space%comm_work)
    space%size = 0
    space%maxdim = 0
    space%beta = 0.0_psb_dpk_
    space%tol = epsilon(1.0_psb_dpk_)
    space%residual_norm = 0.0_psb_dpk_
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%V%free')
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

  subroutine resize(space, capacity, info)
    class(psb_z_polynomial_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: basis(:,:), projection(:,:)
    integer(psb_ipk_) :: m
    character(len=*), parameter :: name = 'resize'

    info = psb_success_
    if (capacity == space%maxdim) return
    allocate(basis(space%desc%get_local_cols(),capacity), projection(capacity,capacity), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if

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
    real(psb_dpk_) :: scale, previous_norm
    character(len=*), parameter :: name = 'project_last_column'

    associate(w => space%product, h => space%H(1:j,j))
      w = zzero
      call psb_spmm(zone, space%a, space%V%v(:,j), zzero, w, space%desc, info, &
        trans=space%trans, work=space%comm_work)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_spmm')
        return
      end if
      scale = psb_genrm2(w, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        return
      end if

      previous_norm = space%residual_norm
      h = zzero
      if (space%issym) then
        ! Lanczos uses the current and preceding basis vectors only.
        if (j > 1) then
          h(j-1) = previous_norm
          call psb_geaxpby(-h(j-1), space%V%v(:,j-1), zone, w, space%desc, info)
          if (info /= psb_success_) then
            info = psb_err_from_subroutine_
            call psb_errpush(info, name, a_err='psb_geaxpby')
            return
          end if
        end if
        h(j) = real(psb_gedot(space%V%v(:,j), w, space%desc, info), kind=psb_dpk_)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedot')
          return
        end if
        call psb_geaxpby(-h(j), space%V%v(:,j), zone, w, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
      else
        call orthogonalize(w, space%V%v(:,1:j), space%desc, info, h)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='orthogonalize')
          return
        end if
      end if
    end associate

    call save_residual(space, j, space%product, scale, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='save_residual')
      return
    end if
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
    character(len=*), parameter :: name = 'orthogonalize'

    info = psb_success_
    if (present(h)) h = zzero
    nrow = desc%get_local_rows()
    ! Two passes of modified Gram-Schmidt reduce loss of orthogonality.
    do pass = 1, 2
      do i = 1, size(basis,2,kind=psb_ipk_)
        coeff = psb_gedot(basis(:,i), w, desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedot')
          return
        end if
        call psb_geaxpby(-coeff, basis(:,i), zone, w, desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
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
    complex(psb_dpk_), allocatable :: previous(:)
    character(len=*), parameter :: name = 'save_residual'

    w(space%desc%get_local_rows()+1:) = zzero
    norm = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      return
    end if
    if (.not. ieee_is_finite(norm) .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      return
    end if
    ! Swap the two work vectors so expansion can reuse the previous residual.
    call move_alloc(space%residual, previous)
    call move_alloc(w, space%residual)
    call move_alloc(previous, w)
    space%residual_norm = norm
    space%breakdown = norm <= space%tol*scale .or. j >= space%desc%get_global_rows()
  end subroutine save_residual

  module procedure allocate_comm_work
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: i, peers, receive, send
    integer(psb_ipk_), parameter :: exchanges(*) = [psb_comm_halo_, psb_comm_ovr_, psb_comm_mov_]
    integer(psb_ipk_), pointer :: indices(:)
    integer(psb_epk_) :: length
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'allocate_comm_work'

    info = psb_success_
    call psb_erractionsave(err_act)
    ctxt = desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    length = max(1_psb_epk_, min_size)
    call psb_info(ctxt, me, np)
    if (np < 1 .or. me < 0) then
      info = psb_err_context_error_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (np > 1) then
      do i = 1, size(exchanges)
        call desc%get_list_p(exchanges(i), indices, peers, receive, send, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='desc%get_list_p')
          goto 9999
        end if
        ! Both buffers hold all columns. The array swap requires one extra entry.
        length = max(length, max(1_psb_epk_,int(width,psb_epk_)*receive) &
          + max(1_psb_epk_,int(width,psb_epk_)*send) + 1)
      end do
    end if
    if (length > huge(0_psb_ipk_)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    allocate(work(length), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure allocate_comm_work
end submodule psb_zkrylov_impl
