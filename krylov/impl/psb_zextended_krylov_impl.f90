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
submodule (psb_zkrylov_mod) psb_zextended_krylov_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : psb_geaxpby, psb_gedot, psb_gedots, psb_geqr, psb_genrm2, psb_halo, psb_info, psb_spmm, &
    psb_toupper, psb_mpk_, psb_success_, psb_err_alloc_dealloc_, psb_err_from_subroutine_, psb_err_invalid_input_, &
    psb_err_invalid_vect_state_, psb_err_invalid_mvect_state_, psb_err_invalid_a_and_cd_state_, &
    psb_err_invalid_matrix_sizes_, psb_cmp_ctxt
  use psb_base_mod, only : psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_errpush, psb_error_handler
  use psb_z_base_multivect_mod, only : psb_z_qr_check_rank
  use psb_linsolve_mod, only : psb_krylov
  use psb_base_linsolve_conv_mod, only : psb_istop_bn2_
  implicit none
  external :: zgemm

contains
  module procedure psb_z_init_extended_krylov
    type(psb_zspmat_type), pointer :: operator
    type(psb_desc_type), pointer :: layout
    type(psb_z_vect_type), pointer :: start
    class(psb_zprec_type), pointer :: preconditioner
    complex(psb_dpk_), allocatable :: first(:,:)
    real(psb_dpk_) :: basis_tol, solve_tol, norm
    integer(psb_ipk_) :: capacity, max_solve_steps, restart, nr, nc, cleanup_info
    character(:), allocatable :: method
    character :: op
    logical :: symmetric, invariant_operator
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_init_extended_krylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(desc)) ctxt = desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    layout => desc
    operator => a
    start => v0
    preconditioner => prec

    if (.not. associated(layout) .or. .not. associated(operator)) then
      info = psb_err_invalid_a_and_cd_state_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (.not. layout%is_asb() .or. .not. operator%is_asb()) then
      info = psb_err_invalid_a_and_cd_state_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (layout%get_global_rows() < 1 .or. layout%get_global_rows() /= layout%get_global_cols()) then
      info = psb_err_invalid_matrix_sizes_
      call psb_errpush(info, name)
      goto 9999
    end if

    nr = layout%get_local_rows()
    nc = layout%get_local_cols()
    info = psb_err_invalid_vect_state_
    if (associated(start)) then
      if (start%is_asb() .and. start%get_nrows() >= nr) info = psb_success_
    end if
    if (info /= psb_success_) then
      call psb_errpush(info, name)
      goto 9999
    end if

    info = psb_err_invalid_input_
    if (associated(preconditioner)) then
      ! All preconditioners share the parallel context, but manage their own storage.
      if (psb_cmp_ctxt(preconditioner%ctxt, ctxt)) info = psb_success_
    end if
    if (info /= psb_success_) then
      call psb_errpush(info, name, a_err='prec')
      goto 9999
    end if

    capacity = min(8_psb_ipk_, column_limit(layout))
    if (present(maxdim)) capacity = min(maxdim, column_limit(layout))
    basis_tol = epsilon(1.0_psb_dpk_)
    if (present(tol)) basis_tol = tol
    solve_tol = sqrt(epsilon(1.0_psb_dpk_))
    if (present(inner_tol)) solve_tol = inner_tol
    max_solve_steps = 1000
    if (present(inner_maxit)) max_solve_steps = inner_maxit
    restart = 10
    if (present(inner_restart)) restart = inner_restart
    symmetric = .false.
    if (present(issym)) symmetric = issym

    op = 'N'
    if (present(trans)) op = psb_toupper(trans)
    if (op /= 'N' .and. op /= 'T' .and. op /= 'C') then
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err=op)
      goto 9999
    end if

    ! The symmetry-dependent inner solvers apply the original operator.
    invariant_operator = (op == 'N')
    if (op == 'C') invariant_operator = symmetric
    method = 'GMRES'
    if (present(solver)) method = trim(psb_toupper(adjustl(solver)))

    if (capacity < 1 .or. .not. valid_tolerance(basis_tol) .or. &
        .not. valid_inner_controls(solve_tol, max_solve_steps, restart)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    select case (method)
    case ('CG', 'FCG', 'SSTEPCG', 'MINRES', 'PMINRES')
      if (.not. invariant_operator) then
        info = psb_err_invalid_input_
        call psb_errpush(info, name, a_err=method)
        goto 9999
      end if
    case ('GMRES', 'RGMRES', 'GCR', 'CGS', 'BICG', 'BICGSTAB', 'BICGSTABL')
    case default
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err=method)
      goto 9999
    end select

    allocate(first(nc,1), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    first = zzero
    first(1:nr,1) = start%get_vect(nr)
    norm = psb_genrm2(first(:,1), layout, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      goto 9999
    end if
    if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err='v0')
      goto 9999
    end if
    first = first/norm
    call psb_halo(first, layout, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_halo')
      goto 9999
    end if

    call space%free(info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%free')
      goto 9999
    end if
    space%desc => layout
    space%a => operator
    space%v0 => start
    space%prec => preconditioner
    space%trans = op
    call move_alloc(method, space%solver)
    space%issym = symmetric
    space%beta = norm
    space%tol = basis_tol
    space%inner_tol = solve_tol
    space%inner_maxit = max_solve_steps
    space%inner_restart = restart

    call allocate_comm_work(layout, 2_psb_ipk_, 2_psb_epk_*nc, space%comm_work, info)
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
    allocate(space%product_input(nc,2), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9998
    end if
    call space%inner_rhs%all(nc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='inner_rhs%all')
      goto 9998
    end if
    call space%inner_solution%all(nc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='inner_solution%all')
      goto 9998
    end if
    call space%inner_rhs%set_asb()
    call space%inner_solution%set_asb()
    call append_columns(space, first, info, gram)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='append_columns')
      goto 9998
    end if

    ! Keep the first basis vector if the inverse solve needs to be retried.
    call space%expand(info, gram)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%expand')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9998 call space%free(cleanup_info)
9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_expand_v_extended_krylov
    call space%expand_dv(1_psb_ipk_, info, gram)
  end procedure

  module procedure psb_z_expand_dv_extended_krylov
    integer(psb_ipk_) :: step
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_expand_dv_extended_krylov'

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
    if (present(gram)) then
      if (.not. allocated(gram)) then
        info = psb_err_invalid_input_
        call psb_errpush(info, name, a_err='gram')
        goto 9999
      end if
      if (any(shape(gram) /= space%size)) then
        info = psb_err_invalid_input_
        call psb_errpush(info, name, a_err='gram')
        goto 9999
      end if
    end if
    do step = 1, d
      if (space%breakdown) exit
      call expand_pair(space, info, gram)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='expand_pair')
        goto 9999
      end if
    end do

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_reorth_extended_krylov
    complex(psb_dpk_), allocatable :: q(:,:), h(:,:)
    real(psb_dpk_) :: norm, first_norm
    integer(psb_ipk_) :: m, nc, j, last
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reorth_extended_krylov'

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
    nc = space%desc%get_local_cols()
    allocate(q(nc,m), h(m,m), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    q(:,:) = space%V%v(:,1:m)
    do j = 1, m
      call orthogonalize(space%desc, q(:,1:j-1), q(:,j), info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='orthogonalize')
        goto 9999
      end if
      norm = psb_genrm2(q(:,j), space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        goto 9999
      end if
      if (.not. ieee_is_finite(norm) .or. norm <= 0.0_psb_dpk_) then
        info = psb_err_invalid_mvect_state_
        call psb_errpush(info, name, a_err='Breakdown during reorthogonalization')
        goto 9999
      end if
      if (j == 1) first_norm = norm
      q(:,j) = q(:,j)/norm
    end do
    do j = 1, m, 2
      last = min(j+1,m)
      call project_products(space, q, q(:,j:last), .false., h(:,j:last), info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='project_products')
        goto 9999
      end if
    end do
    if (space%issym) h = 0.5_psb_dpk_*h + 0.5_psb_dpk_*transpose(conjg(h))
    space%V%v(:,1:m) = q
    space%H(1:m,1:m) = h
    space%beta = space%beta*first_norm

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_z_squeeze_extended_krylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_squeeze_extended_krylov'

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

  module procedure psb_z_reallocate_extended_krylov
    integer(psb_ipk_) :: capacity, limit
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_reallocate_extended_krylov'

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
    limit = column_limit(space%desc)
    capacity = space%maxdim + min(space%maxdim, limit-space%maxdim)
    call resize(space, capacity, info)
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

  module procedure psb_z_extended_krylov_inner_info
    iter = space%inner_iter
    err = space%inner_err
  end procedure

  module procedure psb_z_free_extended_krylov
    integer(psb_ipk_) :: status
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_z_free_extended_krylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()

    ! Release owned storage even when unwinding a failed initialization.
    nullify(space%a, space%v0, space%desc, space%prec)
    call space%V%free(info)
    call space%inner_rhs%free(status)
    if (info == psb_success_) info = status
    call space%inner_solution%free(status)
    if (info == psb_success_) info = status
    if (allocated(space%H)) then
      deallocate(space%H, stat=status)
      if (info == psb_success_) info = status
    end if
    if (allocated(space%solver)) then
      deallocate(space%solver, stat=status)
      if (info == psb_success_) info = status
    end if
    if (allocated(space%comm_work)) then
      deallocate(space%comm_work, stat=status)
      if (info == psb_success_) info = status
    end if
    if (allocated(space%product_input)) then
      deallocate(space%product_input, stat=status)
      if (info == psb_success_) info = status
    end if
    space%size = 0
    space%maxdim = 0
    space%beta = 0.0_psb_dpk_
    space%tol = epsilon(1.0_psb_dpk_)
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
    space%inner_tol = sqrt(epsilon(1.0_psb_dpk_))
    space%inner_maxit = 1000
    space%inner_restart = 10
    space%inner_iter = 0
    space%inner_err = huge(1.0_psb_dpk_)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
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

  subroutine expand_pair(space, info, gram)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    complex(psb_dpk_), allocatable :: q(:,:)
    complex(psb_dpk_) :: r(2,2)
    real(psb_dpk_) :: scale, norm, relative_norm(2)
    integer(psb_ipk_) :: b, j, m, nc
    character(len=*), parameter :: name = 'expand_pair'

    info = psb_success_
    m = space%size
    b = 2
    if (m == 1) b = 1  ! Complete the initial pair, or retry its inverse solve.
    if (column_limit(space%desc)-m < b) then
      space%breakdown = .true.
      return
    end if
    nc = space%desc%get_local_cols()
    allocate(q(nc,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    if (b == 2) then
      call apply_matrix(space, space%V%v(:,m-1:m-1), .false., q(:,1:1), info)
      if (info /= psb_success_) return
    end if
    call inverse_apply(space, m, q(:,b), info)
    if (info /= psb_success_) return

    ! Scale the orthogonalized candidates separately before QR. The forward
    ! and inverse images can have very different magnitudes.
    do j = 1, b
      scale = psb_genrm2(q(:,j), space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        return
      end if
      call orthogonalize(space%desc, space%V%v(:,1:m), q(:,j), info)
      if (info /= psb_success_) return
      norm = psb_genrm2(q(:,j), space%desc, info)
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
      if (norm <= space%tol*scale) then
        space%breakdown = .true.
        return
      end if
      relative_norm(j) = norm/scale
      q(:,j) = q(:,j)/norm
    end do
    call normalize_block(q, r(1:b,1:b), space%desc, space%comm_work, info)
    if (info /= psb_success_) return
    ! Rank loss is a normal end of expansion. Test R without raising a QR error.
    call psb_z_qr_check_rank(r(1:b,1:b), info)
    if (info == psb_err_invalid_mvect_state_) then
      space%breakdown = .true.
      info = psb_success_
      return
    end if
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_z_qr_check_rank')
      return
    end if
    if (abs(r(b,b))*relative_norm(b) <= space%tol) then
      space%breakdown = .true.
      return
    end if

    call append_columns(space, q, info, gram)
    if (info == psb_success_) space%breakdown = column_limit(space%desc)-space%size < 2
  end subroutine expand_pair

  subroutine inverse_apply(space, j, x, info)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in) :: j
    complex(psb_dpk_), intent(out) :: x(:)
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: ax(:,:)
    real(psb_dpk_) :: rhs_norm, residual, estimate
    integer(psb_ipk_) :: nr, nc, steps, remaining, restart
    character(len=*), parameter :: name = 'inverse_apply'

    space%inner_iter = 0
    space%inner_err = huge(1.0_psb_dpk_)
    if (.not. valid_inner_controls(space%inner_tol, space%inner_maxit, space%inner_restart)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      return
    end if

    nr = space%desc%get_local_rows()
    nc = space%desc%get_local_cols()
    allocate(ax(nc,1), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if

    rhs_norm = psb_genrm2(space%V%v(:,j), space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      return
    end if
    call space%inner_solution%set(zzero)
    do while (space%inner_iter < space%inner_maxit)
      remaining = space%inner_maxit-space%inner_iter
      restart = min(space%inner_restart,remaining)
      ! Check the true residual at every GMRES restart. If a recursive
      ! estimate stopped early, continue from the current solution.
      if (space%solver == 'GMRES' .or. space%solver == 'RGMRES') remaining = restart
      call space%inner_rhs%set(space%V%v(:,j))
      call psb_krylov(space%solver, space%a, space%prec, space%inner_rhs, space%inner_solution, &
        space%inner_tol, space%desc, info, itmax=remaining, iter=steps, &
        err=estimate, irst=restart, istop=psb_istop_bn2_, trans=space%trans)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_krylov')
        return
      end if
      space%inner_iter = space%inner_iter + steps

      x = space%inner_solution%get_vect(nc)
      call apply_matrix(space, reshape(x,[nc,1]), .false., ax, info)
      if (info /= psb_success_) return
      ax(1:nr,1) = space%V%v(1:nr,j) - ax(1:nr,1)
      residual = psb_genrm2(ax(:,1), space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        return
      end if
      if (.not. ieee_is_finite(residual)) exit
      space%inner_err = residual/rhs_norm
      if (space%inner_err <= space%inner_tol) return
      if (steps <= 0) exit
    end do
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err='psb_krylov (inner tolerance)')
  end subroutine inverse_apply

  subroutine append_columns(space, q, info, gram)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    complex(psb_dpk_), intent(in) :: q(:,:)
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    complex(psb_dpk_), allocatable :: top(:,:), diagonal(:,:), adjoint_columns(:,:), w(:,:)
    integer(psb_ipk_) :: m, b, last, j
    character(len=*), parameter :: name = 'append_columns'

    m = space%size
    b = size(q,2,kind=psb_ipk_)
    last = m+b
    if (last > space%maxdim) then
      call space%reallocate(info)
      if (info /= psb_success_) return
    end if
    allocate(top(m,b), diagonal(b,b), adjoint_columns(m,b), w(size(q,1),b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    ! Project the actual products, including the effect of inexact inverse solves.
    call apply_matrix(space, q, .false., w, info, halo_valid=.true.)
    if (info /= psb_success_) return
    call project(space%desc, q, w, diagonal, info)
    if (info /= psb_success_) return
    call project(space%desc, space%V%v(:,1:m), w, top, info)
    if (info /= psb_success_) return
    if (space%issym) then
      adjoint_columns = top
      diagonal = 0.5_psb_dpk_*diagonal + 0.5_psb_dpk_*transpose(conjg(diagonal))
    else if (m > 0) then
      call project_products(space, space%V%v(:,1:m), q, .true., adjoint_columns, info, halo_valid=.true.)
      if (info /= psb_success_) return
    end if

    space%V%v(:,m+1:last) = q
    space%H(1:m,m+1:last) = top
    space%H(m+1:last,1:m) = transpose(conjg(adjoint_columns))
    space%H(m+1:last,m+1:last) = diagonal
    space%size = last
    if (present(gram)) then
      do j = m+1, last
        call grow_residual_gram(space%H, j, 1_psb_ipk_, space%desc, gram, info)
        if (info /= psb_success_ .or. j == space%desc%get_global_rows()) return
        call gram_column(space, gram, j, j, w(:,j-m:j-m), info)
        if (info /= psb_success_) return
      end do
      if (last >= 4) then
        ! Avoid cancellation when the previous inverse defect becomes small.
        call apply_matrix(space, space%V%v(:,last-2:last-2), .false., w(:,1:1), info)
        if (info == psb_success_) call gram_column(space, gram, last, last-2, w(:,1:1), info)
      end if
    end if
  end subroutine append_columns

  subroutine project_products(space, basis, x, adjoint, coeff, info, halo_valid)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    complex(psb_dpk_), intent(in) :: basis(:,:), x(:,:)
    logical, intent(in) :: adjoint
    complex(psb_dpk_), intent(out) :: coeff(:,:)
    integer(psb_ipk_), intent(out) :: info
    logical, optional, intent(in) :: halo_valid
    complex(psb_dpk_), allocatable :: w(:,:)
    character(len=*), parameter :: name = 'project_products'

    allocate(w(size(x,1),size(x,2)), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call apply_matrix(space, x, adjoint, w, info, halo_valid)
    if (info /= psb_success_) return
    call project(space%desc, basis, w, coeff, info)
  end subroutine project_products

  subroutine project(desc, basis, w, coeff, info)
    type(psb_desc_type), intent(in) :: desc
    complex(psb_dpk_), intent(in) :: basis(:,:), w(:,:)
    complex(psb_dpk_), intent(out) :: coeff(:,:)
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_) :: i, j
    character(len=*), parameter :: name = 'project'

    info = psb_success_
    do j = 1, size(w,2,kind=psb_ipk_)
      do i = 1, size(basis,2,kind=psb_ipk_)
        coeff(i,j) = psb_gedot(basis(:,i), w(:,j), desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedot')
          return
        end if
      end do
    end do
  end subroutine project

  subroutine orthogonalize(desc, basis, x, info)
    type(psb_desc_type), intent(in) :: desc
    complex(psb_dpk_), intent(in) :: basis(:,:)
    complex(psb_dpk_), intent(inout) :: x(:)
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_) :: coeff
    integer(psb_ipk_) :: i, pass
    character(len=*), parameter :: name = 'orthogonalize'

    info = psb_success_
    do pass = 1, 2
      do i = 1, size(basis,2,kind=psb_ipk_)
        coeff = psb_gedot(basis(:,i), x, desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedot')
          return
        end if
        call psb_geaxpby(-coeff, basis(:,i), zone, x, desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
      end do
    end do
  end subroutine orthogonalize

  module procedure grow_residual_gram
    complex(psb_dpk_), allocatable :: grown(:,:), rows(:,:)
    integer(psb_ipk_) :: old, i
    integer(psb_mpk_) :: k, width
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'grow_residual_gram'

    info = psb_success_
    call psb_erractionsave(err_act)
    ctxt = desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    old = m-b
    allocate(grown(m,m), rows(b,old), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    grown = zzero
    if (old > 0 .and. m < desc%get_global_rows()) then
      ! For the new orthonormal block Q, Q^* F is the new block row of H.
      ! The old defects become (I - Q Q^*) F. At full dimension they vanish.
      grown(1:old,1:old) = gram
      rows = h(old+1:m,1:old)
      k = int(old,psb_mpk_)
      width = int(b,psb_mpk_)
      call zgemm('C', 'N', k, k, width, -zone, rows, width, rows, width, zone, grown, int(m,psb_mpk_))
      ! The image of each earlier forward block is already in the basis.
      do i = 1, m-2*b, 2*b
        grown(i:i+b-1,:) = zzero
        grown(:,i:i+b-1) = zzero
      end do
    end if
    call move_alloc(grown, gram)

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  subroutine gram_column(space, gram, m, j, w, info)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    complex(psb_dpk_), contiguous, intent(inout) :: gram(:,:), w(:,:)
    integer(psb_ipk_), intent(in) :: m, j
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: work(:,:), coeff(:,:)
    integer(psb_ipk_) :: i
    integer(psb_mpk_) :: nr, nc, dim
    character(len=*), parameter :: name = 'gram_column'

    info = psb_success_
    nr = int(space%desc%get_local_rows(),psb_mpk_)
    nc = int(space%desc%get_local_cols(),psb_mpk_)
    dim = int(m,psb_mpk_)
    ! Reuse op(A) v_j from the projection to form w = F_j.
    if (nr > 0) call zgemm('N', 'N', nr, 1_psb_mpk_, dim, -zone, space%V%v, nc, &
      space%H(1:m,j:j), dim, zone, w, nc)
    if (m > 1) then
      ! F^* w = V^* op(A)^* w - H^* (V^* w).
      allocate(work(nc,2), coeff(m,2), stat=info)
      if (info /= psb_success_) then
        info = psb_err_alloc_dealloc_
        call psb_errpush(info, name)
        return
      end if
      call apply_matrix(space, w, .not. space%issym, work(:,1:1), info)
      if (info /= psb_success_) return
      work(:,2) = w(:,1)
      call psb_gedots(coeff, space%V%v(:,1:m), work, space%desc)
      gram(:,j) = coeff(:,1)
      call zgemm('C', 'N', dim, 1_psb_mpk_, dim, -zone, space%H, size(space%H,1,kind=psb_mpk_), &
        coeff(:,2:2), dim, zone, gram(:,j:j), dim)
      do i = 1, m-2, 2
        gram(i,j) = zzero
      end do
    end if
    gram(j,j) = psb_gedot(w(:,1), w(:,1), space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_gedot')
      return
    end if
    gram(j,:) = conjg(gram(:,j))
  end subroutine gram_column

  subroutine apply_matrix(space, x, adjoint, y, info, halo_valid)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    complex(psb_dpk_), intent(in) :: x(:,:)
    logical, intent(in) :: adjoint
    complex(psb_dpk_), intent(out) :: y(:,:)
    integer(psb_ipk_), intent(out) :: info
    logical, optional, intent(in) :: halo_valid
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: width
    character :: trans
    logical :: conjugate, doswap
    character(len=*), parameter :: name = 'apply_matrix'

    width = size(x,2,kind=psb_ipk_)
    trans = space%trans
    ! The adjoint of the plain transpose applies conj(A) via conj(A*conj(x)).
    conjugate = adjoint .and. trans == 'T'
    if (conjugate) then
      space%product_input(:,1:width) = conjg(x)
    else
      space%product_input(:,1:width) = x
    end if
    if (adjoint) then
      trans = merge('C', 'N', trans == 'N')
    end if
    y = zzero
    call psb_info(space%desc%get_context(), me, np)
    doswap = np > 1
    if (present(halo_valid) .and. trans == 'N') doswap = doswap .and. .not. halo_valid
    call psb_spmm(zone, space%a, space%product_input(:,1:width), zzero, y, space%desc, info, &
      trans=trans, work=space%comm_work, doswap=doswap)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_spmm')
      return
    end if
    if (conjugate) y = conjg(y)
  end subroutine apply_matrix

  subroutine normalize_block(q, r, desc, work, info)
    complex(psb_dpk_), allocatable, intent(inout) :: q(:,:)
    complex(psb_dpk_), intent(inout) :: r(:,:), work(:)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    type(psb_z_multivect_type) :: x
    character(len=*), parameter :: name = 'normalize_block'

    allocate(psb_z_base_multivect_type :: x%v, stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call move_alloc(q, x%v%v)
    call x%set_asb()
    call psb_geqr(x, r, desc, info, work=work, complete=.true.)
    call move_alloc(x%v%v, q)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geqr')
      return
    end if
  end subroutine normalize_block

  subroutine resize(space, capacity, info)
    class(psb_z_extended_krylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    complex(psb_dpk_), allocatable :: basis(:,:), h(:,:)
    integer(psb_ipk_) :: m
    character(len=*), parameter :: name = 'resize'

    info = psb_success_
    if (capacity == space%maxdim) return
    allocate(basis(space%desc%get_local_cols(),capacity), h(capacity,capacity), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    basis = zzero
    h = zzero
    m = space%size
    if (m > 0) then
      basis(:,1:m) = space%V%v(:,1:m)
      h(1:m,1:m) = space%H(1:m,1:m)
    end if
    call move_alloc(basis, space%V%v)
    call move_alloc(h, space%H)
    call space%V%set_asb()
    space%maxdim = capacity
  end subroutine resize

  function column_limit(desc) result(limit)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_) :: limit

    limit = int(min(desc%get_global_rows(),int(huge(limit),psb_lpk_)),psb_ipk_)
  end function column_limit

  logical function valid_tolerance(tol)
    real(psb_dpk_), intent(in) :: tol

    valid_tolerance = ieee_is_finite(tol) .and. tol >= 0.0_psb_dpk_ .and. tol <= 1.0_psb_dpk_
  end function valid_tolerance

  logical function valid_inner_controls(tol, maxit, restart)
    real(psb_dpk_), intent(in) :: tol
    integer(psb_ipk_), intent(in) :: maxit, restart

    valid_inner_controls = valid_tolerance(tol) .and. tol > 0.0_psb_dpk_ .and. maxit > 0 .and. restart > 0
  end function valid_inner_controls
end submodule psb_zextended_krylov_impl
