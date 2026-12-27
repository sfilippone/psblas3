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
submodule (psb_ckrylov_mod) psb_cextended_blockkrylov_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : psb_geaxpby, psb_gedots, psb_geasb, psb_geqr, psb_genrm2, &
    psb_spmm, psb_sum, psb_toupper, &
    psb_mpk_, psb_success_, psb_err_alloc_dealloc_, psb_err_from_subroutine_, psb_err_invalid_input_, &
    psb_err_invalid_mvect_size_, psb_err_invalid_mvect_state_, psb_err_invalid_a_and_cd_state_, &
    psb_err_invalid_matrix_sizes_, psb_cmp_ctxt
  use psb_base_mod, only : psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_errpush, psb_error_handler
  use psb_c_base_multivect_mod, only : psb_c_qr_check_rank
  use psb_linsolve_mod, only : psb_krylov
  use psb_base_linsolve_conv_mod, only : psb_istop_bn2_
  implicit none
  external :: cgemm

contains
  module procedure psb_c_init_extended_blockkrylov
    class(psb_c_base_multivect_type), pointer :: start

    start => v0
    call init_block(space, a, start, desc, prec, info, maxdim, tol, issym, &
      solver, inner_tol, inner_maxit, inner_restart, trans, gram, &
      'psb_c_init_extended_blockkrylov')
  end procedure

  module procedure psb_c_init_mvect_extended_blockkrylov
    class(psb_c_base_multivect_type), pointer :: start

    nullify(start)
    if (associated(v0)) then
      if (allocated(v0%v)) start => v0%v
    end if
    call init_block(space, a, start, desc, prec, info, maxdim, tol, issym, &
      solver, inner_tol, inner_maxit, inner_restart, trans, gram, &
      'psb_c_init_mvect_extended_blockkrylov')
  end procedure

  subroutine init_block(space, a, v0, desc, prec, info, maxdim, tol, issym, &
      solver, inner_tol, inner_maxit, inner_restart, trans, gram, name)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    type(psb_cspmat_type), pointer, intent(in) :: a
    class(psb_c_base_multivect_type), pointer, intent(in) :: v0
    type(psb_desc_type), pointer, intent(in) :: desc
    class(psb_cprec_type), pointer, intent(in) :: prec
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_), optional, intent(in) :: maxdim
    real(psb_spk_), optional, intent(in) :: tol
    logical, optional, intent(in) :: issym
    character(*), optional, intent(in) :: solver
    real(psb_spk_), optional, intent(in) :: inner_tol
    integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
    character, optional, intent(in) :: trans
    complex(psb_spk_), allocatable, optional, intent(out) :: gram(:,:)
    character(*), intent(in) :: name
    type(psb_cspmat_type), pointer :: operator
    type(psb_desc_type), pointer :: layout
    class(psb_c_base_multivect_type), pointer :: start
    class(psb_cprec_type), pointer :: preconditioner
    real(psb_spk_) :: basis_tol, solve_tol
    integer(psb_ipk_) :: capacity, max_solve_steps, restart, b, cleanup_info
    character(:), allocatable :: method
    character :: op
    logical :: symmetric, invariant_operator
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act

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

    b = 0
    if (associated(start)) then
      if (start%is_asb() .and. start%get_nrows() >= layout%get_local_rows()) b = start%get_ncols()
    end if
    if (b < 1 .or. b > layout%get_global_rows()) then
      info = psb_err_invalid_mvect_size_
      call psb_errpush(info, name, a_err='Invalid starting block', i_err=[b])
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

    capacity = min(8_psb_ipk_, block_limit(layout, b))
    if (present(maxdim)) capacity = min(maxdim, block_limit(layout, b))
    basis_tol = epsilon(1.0_psb_spk_)
    if (present(tol)) basis_tol = tol
    solve_tol = sqrt(epsilon(1.0_psb_spk_))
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
    case ('CG', 'DP-BCG')
      if (.not. invariant_operator) then
        info = psb_err_invalid_input_
        call psb_errpush(info, name, a_err=method)
        goto 9999
      end if
    case ('GMRES', 'RGMRES')
    case default
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err=method)
      goto 9999
    end select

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
    space%bsize = b
    space%tol = basis_tol
    space%inner_tol = solve_tol
    space%inner_maxit = max_solve_steps
    space%inner_restart = restart

    call start_basis(space, start, capacity, info, gram)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='start_basis')
      goto 9998
    end if
    call new_block(space%inner_solution, layout, start, b, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='new_block')
      goto 9998
    end if

    ! Keep the first basis block if the inverse solve needs to be retried.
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
  end subroutine init_block

  module procedure psb_c_expand_v_extended_blockkrylov
    call space%expand_dv(1_psb_ipk_, info, gram)
  end procedure

  module procedure psb_c_expand_dv_extended_blockkrylov
    integer(psb_ipk_) :: step
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_c_expand_dv_extended_blockkrylov'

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
      if (any(shape(gram) /= space%size*space%bsize)) then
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

  module procedure psb_c_reorth_extended_blockkrylov
    type(psb_c_extended_blockkrylov_type) :: tmp
    type(psb_c_multivect_type) :: w
    complex(psb_spk_), allocatable :: beta(:,:)
    integer(psb_ipk_) :: j, b
    integer(psb_mpk_) :: nb
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_c_reorth_extended_blockkrylov'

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
    ! Rebuild in block order. Commit only after every QR and projection succeeds.
    b = space%bsize
    tmp%bsize = b
    tmp%a => space%a
    tmp%desc => space%desc
    tmp%v0 => space%v0
    tmp%trans = space%trans
    tmp%issym = space%issym
    tmp%tol = space%tol
    call start_basis(tmp, space%V(1)%v, space%maxdim, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='start_basis')
      goto 9999
    end if
    if (space%size > 1) then
      call new_block(w, space%desc, space%v0, b, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='new_block')
        goto 9999
      end if
    end if
    do j = 2, space%size
      call psb_geaxpby(cone, space%V(j), czero, w, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        goto 9999
      end if
      call append_blocks(tmp, w, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='append_blocks')
        goto 9999
      end if
      if (tmp%breakdown) then
        info = psb_err_invalid_mvect_state_
        call psb_errpush(info, name, a_err='Breakdown during reorthogonalization')
        goto 9999
      end if
    end do

    ! V_old(1) = V_new(1) R, so the new starting factor is R beta_old.
    allocate(beta(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if
    nb = int(b, psb_mpk_)
    call cgemm('N', 'N', nb, nb, nb, cone, tmp%beta, nb, space%beta, nb, czero, beta, nb)
    call move_alloc(beta, space%beta)
    call move_alloc(tmp%V, space%V)
    call move_alloc(tmp%H, space%H)

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_c_squeeze_extended_blockkrylov
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_c_squeeze_extended_blockkrylov'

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

  module procedure psb_c_reallocate_extended_blockkrylov
    integer(psb_ipk_) :: capacity, limit
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_c_reallocate_extended_blockkrylov'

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
    limit = block_limit(space%desc, space%bsize)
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

  module procedure psb_c_extended_blockkrylov_inner_info
    iter = space%inner_iter
    err = space%inner_err
  end procedure

  module procedure psb_c_free_extended_blockkrylov
    integer(psb_ipk_) :: i, status
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_c_free_extended_blockkrylov'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(space%desc)) ctxt = space%desc%get_context()

    ! Release owned storage even when unwinding a failed initialization.
    nullify(space%a, space%v0, space%desc, space%prec)
    if (allocated(space%V)) then
      do i = 1, size(space%V)
        call space%V(i)%free(status)
        if (info == psb_success_) info = status
      end do
      deallocate(space%V, stat=status)
      if (info == psb_success_) info = status
    end if
    if (allocated(space%beta)) then
      deallocate(space%beta, stat=status)
      if (info == psb_success_) info = status
    end if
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
    space%size = 0
    space%maxdim = 0
    space%bsize = 0
    space%tol = epsilon(1.0_psb_spk_)
    space%issym = .false.
    space%breakdown = .false.
    space%trans = 'N'
    space%inner_tol = sqrt(epsilon(1.0_psb_spk_))
    space%inner_maxit = 1000
    space%inner_restart = 10
    space%inner_iter = 0
    space%inner_err = huge(1.0_psb_spk_)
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

  subroutine new_block(x, desc, mold, n, info)
    type(psb_c_multivect_type), intent(inout) :: x
    type(psb_desc_type), intent(in) :: desc
    class(psb_c_base_multivect_type), intent(in) :: mold
    integer(psb_ipk_), intent(in) :: n
    integer(psb_ipk_), intent(out) :: info
    character(len=*), parameter :: name = 'new_block'

    call psb_geasb(x, desc, info, mold=mold, scratch=.true., n=n)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geasb')
      return
    end if
    call x%set_asb()
  end subroutine new_block

  subroutine start_basis(space, start, capacity, info, gram)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    class(psb_c_base_multivect_type), intent(inout) :: start
    integer(psb_ipk_), intent(in) :: capacity
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable, optional, intent(inout) :: gram(:,:)
    integer(psb_ipk_) :: b, nr
    integer(psb_epk_) :: work_size
    character(len=*), parameter :: name = 'start_basis'

    b = space%bsize
    nr = space%desc%get_local_rows()
    work_size = 2_psb_epk_*space%desc%get_local_cols()
    if (start%has_device_qr()) then
      ! The wrapper takes host workspace. CUDA exchanges use device buffers.
      allocate(space%comm_work(work_size), stat=info)
      if (info /= psb_success_) then
        info = psb_err_alloc_dealloc_
        call psb_errpush(info, name)
        return
      end if
    else
      call allocate_comm_work(space%desc, 2*b, work_size, space%comm_work, info)
      if (info /= psb_success_) return
    end if
    call resize(space, capacity, info)
    if (info /= psb_success_) return
    allocate(space%beta(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call new_block(space%inner_rhs, space%desc, start, b, info)
    if (info /= psb_success_) return
    call new_block(space%V(1), space%desc, start, b, info)
    if (info /= psb_success_) return

    ! Copy only owned rows. QR fills the halo of the normalized block.
    if (nr > 0) call space%V(1)%v%axpby(nr, cone, start, czero, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='V%axpby')
      return
    end if
    call psb_geqr(space%V(1), space%beta, space%desc, info, work=space%comm_work)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geqr')
      return
    end if
    call project_block(space, 1_psb_ipk_, info, gram)
    if (info == psb_success_) space%size = 1
  end subroutine start_basis

  subroutine expand_pair(space, info, gram)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable, optional, intent(inout) :: gram(:,:)
    type(psb_c_multivect_type) :: w
    integer(psb_ipk_) :: b, j, m, n, limit
    character(len=*), parameter :: name = 'expand_pair'

    info = psb_success_
    m = space%size
    b = space%bsize
    n = merge(1, 2, m == 1)
    limit = block_limit(space%desc, b)
    if (limit-m < n) then
      space%breakdown = .true.
      return
    end if

    ! For m=1 only the inverse block is missing, including after a failed solve.
    call inverse_apply(space, info)
    if (info /= psb_success_) return
    call new_block(w, space%desc, space%v0, n*b, info)
    if (info /= psb_success_) return
    if (m == 1) then
      call psb_geaxpby(cone, space%inner_solution, czero, w, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        return
      end if
    else
      ! W = [op(A) V(m-1), op(A)^(-1) V(m)]. Keep both images in one QR.
      call apply_matrix(space, space%V(m-1), space%inner_rhs, info, halo_valid=.true.)
      if (info /= psb_success_) return
      do j = 1, b
        call psb_geaxpby(cone, space%inner_rhs, j, czero, w, j, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
        call psb_geaxpby(cone, space%inner_solution, j, czero, w, b+j, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
      end do
    end if
    call append_blocks(space, w, info, gram)
    if (info == psb_success_ .and. limit-space%size < 2) space%breakdown = .true.
  end subroutine expand_pair

  subroutine inverse_apply(space, info)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(out) :: info
    real(psb_spk_), allocatable :: rhs_norm(:), residual(:)
    integer(psb_ipk_) :: m, steps, remaining, restart
    character(len=*), parameter :: name = 'inverse_apply'

    space%inner_iter = 0
    space%inner_err = huge(1.0_psb_spk_)
    if (.not. valid_inner_controls(space%inner_tol, space%inner_maxit, space%inner_restart)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      return
    end if
    m = space%size
    rhs_norm = psb_genrm2(space%V(m), space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      return
    end if
    call space%inner_solution%set(czero)
    do while (space%inner_iter < space%inner_maxit)
      remaining = space%inner_maxit-space%inner_iter
      restart = min(space%inner_restart, remaining)
      call psb_geaxpby(cone, space%V(m), czero, space%inner_rhs, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        return
      end if
      call psb_krylov(space%solver, space%a, space%prec, space%inner_rhs, space%inner_solution, &
        space%inner_tol, space%desc, info, itmax=remaining, iter=steps, irst=restart, &
        istop=psb_istop_bn2_, trans=space%trans)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_krylov')
        return
      end if
      space%inner_iter = space%inner_iter + steps

      ! Check each original right-hand side. A recursive estimate may stop early.
      call apply_matrix(space, space%inner_solution, space%inner_rhs, info)
      if (info /= psb_success_) return
      call psb_geaxpby(cone, space%V(m), -cone, space%inner_rhs, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        return
      end if
      residual = psb_genrm2(space%inner_rhs, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_genrm2')
        return
      end if
      if (any(.not. ieee_is_finite(residual))) exit
      space%inner_err = maxval(residual/rhs_norm)
      if (space%inner_err <= space%inner_tol) return
      if (steps <= 0) exit
    end do
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err='psb_krylov (inner tolerance)')
  end subroutine inverse_apply

  subroutine append_blocks(space, w, info, gram)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    type(psb_c_multivect_type), intent(inout) :: w
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable, optional, intent(inout) :: gram(:,:)
    type(psb_c_multivect_type) :: q
    complex(psb_spk_), allocatable :: coeff(:,:), r(:,:)
    real(psb_spk_), allocatable :: scale(:), norm(:)
    real(psb_spk_) :: rank_tol
    integer(psb_ipk_) :: b, width, m, last, i, j, pass, status, nc
    character(len=*), parameter :: name = 'append_blocks'

    b = space%bsize
    m = space%size
    width = w%get_ncols()
    last = m + width/b
    allocate(coeff(b,width), r(width,width), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    scale = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      return
    end if
    do pass = 1, 2
      do i = 1, m
        call psb_gedots(space%V(i), w, coeff, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedots')
          return
        end if
        call psb_geaxpby(space%V(i), -coeff, w, space%desc, info, upd_flag=.true.)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
      end do
    end do

    ! Scale columns independently so forward and inverse images of very
    ! different magnitudes do not bias the rank test of the joint QR.
    norm = psb_genrm2(w, space%desc, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_genrm2')
      return
    end if
    if (any(.not. ieee_is_finite(norm)) .or. any(.not. ieee_is_finite(scale))) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      return
    end if
    ! Use the QR roundoff threshold for [V,W] before normalizing W.
    ! Otherwise scaling can promote roundoff in a dependent image to a full block.
    rank_tol = max(space%tol, real(last*b,psb_spk_)*epsilon(1.0_psb_spk_))
    if (any(norm <= rank_tol*scale)) then
      space%breakdown = .true.
      return
    end if
    call new_block(q, space%desc, space%v0, width, info)
    if (info /= psb_success_) return
    do j = 1, width
      call psb_geaxpby(cone/norm(j), w, j, czero, q, j, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        return
      end if
    end do
    if (width > b) then
      call w%free(info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='w%free')
        return
      end if
    end if
    ! Rank loss is a normal end of expansion. Test R without raising a QR error.
    call psb_geqr(q, r, space%desc, info, work=space%comm_work, complete=.true.)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_geqr')
      return
    end if
    call psb_c_qr_check_rank(r, info)
    if (info == psb_err_invalid_mvect_state_) then
      space%breakdown = .true.
      info = psb_success_
      return
    end if
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_c_qr_check_rank')
      return
    end if
    do j = 1, width
      if (abs(r(j,j))*norm(j) <= rank_tol*scale(j)) then
        space%breakdown = .true.
        return
      end if
    end do

    ! Retain only complete pairs. H(1:m*b,1:m*b) is untouched until success.
    if (last > space%maxdim) then
      call space%reallocate(info)
      if (info /= psb_success_) return
    end if
    nc = space%desc%get_local_cols()
    do i = m+1, last
      if (width == b) then
        call move_alloc(q%v, space%V(i)%v)
      else
        call new_block(space%V(i), space%desc, space%v0, b, info)
        if (info /= psb_success_) exit
        ! Copy the full local columns, including the halo already filled by QR.
        do j = 1, b
          call space%V(i)%axpby(nc, cone, q, (i-m-1)*b+j, czero, j, info)
          if (info /= psb_success_) exit
        end do
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='V%axpby')
          exit
        end if
      end if
      call project_block(space, i, info, gram)
      if (info /= psb_success_) exit
    end do
    if (info == psb_success_) then
      space%size = last
    else
      do i = m+1, last
        call space%V(i)%free(status)
      end do
    end if
  end subroutine append_blocks

  subroutine project_block(space, j, info, gram)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in) :: j
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable, optional, intent(inout) :: gram(:,:)
    complex(psb_spk_), allocatable :: coeff(:,:)
    integer(psb_ipk_) :: b, i, first, last
    character(len=*), parameter :: name = 'project_block'

    b = space%bsize
    first = (j-1)*b+1
    last = j*b
    allocate(coeff(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    if (.not. space%issym .and. j > 1) then
      ! H(j,i) = (op(A)^* V(j))^* V(i). No products with old blocks are repeated.
      call apply_matrix(space, space%V(j), space%inner_rhs, info, adjoint=.true., &
        halo_valid=.true.)
      if (info /= psb_success_) return
      do i = 1, j-1
        call psb_gedots(space%inner_rhs, space%V(i), coeff, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_gedots')
          return
        end if
        space%H(first:last,(i-1)*b+1:i*b) = coeff
      end do
    end if
    ! Project the actual products, including the effect of inexact inverse solves.
    call apply_matrix(space, space%V(j), space%inner_rhs, info, halo_valid=.true.)
    if (info /= psb_success_) return
    do i = 1, j
      call psb_gedots(space%V(i), space%inner_rhs, coeff, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_gedots')
        return
      end if
      space%H((i-1)*b+1:i*b,first:last) = coeff
    end do
    if (space%issym) then
      space%H(first:last,first:last) = 0.5_psb_spk_*coeff + 0.5_psb_spk_*transpose(conjg(coeff))
      space%H(first:last,1:first-1) = transpose(conjg(space%H(1:first-1,first:last)))
    end if
    if (present(gram)) then
      call grow_residual_gram(space%H, last, b, space%desc, gram, info)
      if (info /= psb_success_ .or. last == space%desc%get_global_rows()) return
      ! The product op(A) V(j) is still available in inner_rhs.
      call gram_column(space, gram, j, j, info)
      if (info /= psb_success_) return
      if (j >= 4 .and. mod(j,2) == 0) then
        ! Recompute the previous inverse defect after the new pair has absorbed
        ! its leading component. A difference of squared norms loses accuracy.
        call apply_matrix(space, space%V(j-2), space%inner_rhs, info, halo_valid=.true.)
        if (info == psb_success_) call gram_column(space, gram, j, j-2, info)
      end if
    end if
  end subroutine project_block

  subroutine gram_column(space, gram, k, j, info)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    complex(psb_spk_), contiguous, intent(inout) :: gram(:,:)
    integer(psb_ipk_), intent(in) :: k, j
    integer(psb_ipk_), intent(out) :: info
    complex(psb_spk_), allocatable :: dots(:,:)
    integer(psb_ipk_) :: b, m, i, first, last, lo, hi
    integer(psb_mpk_) :: dim, width
    character(len=*), parameter :: name = 'gram_column'

    b = space%bsize
    m = k*b
    first = (j-1)*b+1
    last = j*b
    dim = int(m,psb_mpk_)
    width = int(b,psb_mpk_)
    ! Reuse the two inner solver blocks for W = F_j and op(A)^* W.
    do i = 1, k
      call psb_geaxpby(space%V(i), -space%H((i-1)*b+1:i*b,first:last), space%inner_rhs, space%desc, info, upd_flag=.true.)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_geaxpby')
        return
      end if
    end do
    if (k == 1) then
      call psb_gedots(space%inner_rhs, space%inner_rhs, gram, space%desc, info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_gedots')
        return
      end if
      return
    end if
    allocate(dots(m,2*b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    dots = czero
    ! F^* W = V^* op(A)^* W - H^* (V^* W). Reduce both projections together.
    call apply_matrix(space, space%inner_rhs, space%inner_solution, info, &
      adjoint=.not. space%issym)
    if (info /= psb_success_) return
    do i = 1, k
      lo = (i-1)*b+1
      hi = i*b
      call psb_gedots(space%V(i), space%inner_rhs, dots(lo:hi,1:b), space%desc, info, global=.false.)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_gedots')
        return
      end if
      if (i == j .or. (mod(i,2) == 1 .and. i < k-1)) cycle
      call psb_gedots(space%V(i), space%inner_solution, dots(lo:hi,b+1:2*b), space%desc, info, global=.false.)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_gedots')
        return
      end if
    end do
    call psb_gedots(space%inner_rhs, space%inner_rhs, dots(first:last,b+1:2*b), space%desc, info, global=.false.)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_gedots')
      return
    end if
    call psb_sum(space%desc%get_context(), dots)
    gram(:,first:last) = dots(:,b+1:2*b)
    call cgemm('C', 'N', dim, width, dim, -cone, space%H, size(space%H,1,kind=psb_mpk_), &
      dots, dim, cone, gram(:,first:last), dim)
    gram(first:last,first:last) = dots(first:last,b+1:2*b)
    do i = 1, k-2, 2
      gram((i-1)*b+1:i*b,first:last) = czero
    end do
    gram(first:last,:) = transpose(conjg(gram(:,first:last)))
  end subroutine gram_column

  subroutine apply_matrix(space, x, y, info, adjoint, halo_valid)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    type(psb_c_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out) :: info
    logical, optional, intent(in) :: adjoint, halo_valid
    type(psb_c_multivect_type) :: input
    character :: trans
    logical :: conjugate, doswap
    character(len=*), parameter :: name = 'apply_matrix'

    trans = space%trans
    if (present(adjoint)) then
      if (adjoint) trans = merge('C', 'N', space%trans == 'N')
    end if
    doswap = .true.
    if (present(halo_valid) .and. trans == 'N') doswap = .not. halo_valid
    conjugate = .false.
    ! The adjoint of a plain transpose applies conj(A) via conj(A*conj(x)).
    conjugate = space%trans == 'T' .and. trans == 'N'
    if (conjugate .or. (trans /= 'N' .and. size(space%desc%ovrlap_elem,1) > 0)) then
      ! Transposed products average shared input rows. Keep the basis intact.
      call new_block(input, space%desc, x%v, x%get_ncols(), info)
      if (info /= psb_success_) return
      if (conjugate) then
        call input%set(conjg(x%get_vect()))
      else
        call psb_geaxpby(cone, x, czero, input, space%desc, info)
        if (info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='psb_geaxpby')
          return
        end if
      end if
      call psb_spmm(cone, space%a, input, czero, y, space%desc, info, &
        trans=trans, work=space%comm_work, doswap=doswap)
      if (info == psb_success_ .and. conjugate) call y%set(conjg(y%get_vect()))
    else
      call psb_spmm(cone, space%a, x, czero, y, space%desc, info, &
        trans=trans, work=space%comm_work, doswap=doswap)
    end if
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='psb_spmm')
      return
    end if
  end subroutine apply_matrix

  subroutine resize(space, capacity, info)
    class(psb_c_extended_blockkrylov_type), intent(inout) :: space
    integer(psb_ipk_), intent(in), value :: capacity
    integer(psb_ipk_), intent(out) :: info
    type(psb_c_multivect_type), allocatable :: basis(:)
    complex(psb_spk_), allocatable :: h(:,:)
    integer(psb_ipk_) :: i, n
    character(len=*), parameter :: name = 'resize'

    info = psb_success_
    if (capacity == space%maxdim) return
    n = capacity*space%bsize
    allocate(basis(capacity), h(n,n), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    h = czero
    n = space%size*space%bsize
    if (n > 0) h(1:n,1:n) = space%H(1:n,1:n)
    ! Transfer ownership of each block, including its device storage.
    do i = 1, space%size
      call move_alloc(space%V(i)%v, basis(i)%v)
    end do
    call move_alloc(basis, space%V)
    call move_alloc(h, space%H)
    space%maxdim = capacity
  end subroutine resize

  function block_limit(desc, b) result(limit)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(in) :: b
    integer(psb_ipk_) :: limit

    limit = int(min(desc%get_global_rows()/b, int(huge(b)/b,psb_lpk_)),psb_ipk_)
  end function block_limit

  logical function valid_tolerance(tol)
    real(psb_spk_), intent(in) :: tol

    valid_tolerance = ieee_is_finite(tol) .and. tol >= 0.0_psb_spk_ .and. tol <= 1.0_psb_spk_
  end function valid_tolerance

  logical function valid_inner_controls(tol, maxit, restart)
    real(psb_spk_), intent(in) :: tol
    integer(psb_ipk_), intent(in) :: maxit, restart

    valid_inner_controls = valid_tolerance(tol) .and. tol > 0.0_psb_spk_ .and. maxit > 0 .and. restart > 0
  end function valid_inner_controls
end submodule psb_cextended_blockkrylov_impl
