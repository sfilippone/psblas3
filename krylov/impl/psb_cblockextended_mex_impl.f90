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
submodule (psb_cmex_mod) psb_cblockextended_mex_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : czero, psb_mpk_, log_kind => psb_dpk_, psb_info, psb_max, psb_root_, &
    psb_success_, psb_err_invalid_input_, psb_err_from_subroutine_, psb_err_alloc_dealloc_
  use psb_base_mod, only : psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_err_context_error_, psb_errpush, psb_error_handler
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: cgemm

contains
  module procedure psb_clyapunov_blockextended
    character(*), parameter :: method = 'Block EK Lyapunov'
    integer(psb_mpk_) :: me, np, blas_b
    integer(psb_ipk_) :: b, k, m, step, trace_every, solve_info
    real(psb_spk_) :: scale, rhs_norm, residual, tail_norm
    complex(psb_spk_), allocatable :: factor(:,:), rhs(:,:), solution(:,:), gram(:,:)
    logical :: hermitian_form
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_clyapunov_blockextended'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(desc)) ctxt = desc%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    if (maxit < 1 .or. .not. ieee_is_finite(tol) .or. tol <= 0.0_psb_spk_) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    trace_every = 0
    if (present(trace)) trace_every = trace
    hermitian_form = .false.
    if (present(adjoint)) hermitian_form = adjoint

    call space%init(a, c, desc, prec, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, issym=issym, &
      solver=solver, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=trans, gram=gram)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%init')
      goto 9999
    end if
    b = space%bsize
    blas_b = int(b,psb_mpk_)
    allocate(factor(b,b), rhs(b,b), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      goto 9999
    end if

    ! C = V_1 * beta. The projected RHS has only one nonzero block.
    ! Scale beta before forming its product to keep the residual relative.
    scale = maxval(abs(space%beta))
    if (scale <= 0.0_psb_spk_ .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    factor = space%beta / scale
    call cgemm('N', merge('C', 'T', hermitian_form), blas_b, blas_b, blas_b, cone, &
      factor, blas_b, factor, blas_b, czero, rhs, blas_b)
    rhs_norm = norm2(abs(rhs))
    if (rhs_norm <= 0.0_psb_spk_ .or. .not. ieee_is_finite(rhs_norm)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if

    call psb_info(ctxt, me, np)
    if (trace_every > 0 .and. me == psb_root_) call log_header(method)

    step = 1
    do
      k = space%size
      m = k*b
      if (present(iter)) iter = step
      residual = huge(tol)
      call solve_projected(space%H(1:m,1:m), hermitian_form, factor, solution, solve_info)
      if (solve_info == psb_success_) then
        tail_norm = residual_tail(gram, solution)
        if (psb_errstatus_fatal()) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='residual_tail')
          goto 9999
        end if
        residual = lyapunov_residual(space%H, solution, rhs, rhs_norm, tail_norm, hermitian_form)
        if (psb_errstatus_fatal()) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='lyapunov_residual')
          goto 9999
        end if
      else if (solve_info /= singular_projection) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='solve_projected')
        goto 9999
      end if
      if (.not. ieee_is_finite(residual)) residual = huge(tol)
      call psb_max(ctxt, residual)
      if (present(err)) err = residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), step, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. residual <= tol) exit
      if (step >= maxit .or. space%breakdown) exit
      call space%expand(info, gram)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space%expand')
        goto 9999
      end if
      if (space%size == k) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='solve_projected')
      goto 9999
    end if

    solution = (solution * scale) * scale
    if (any(.not. ieee_is_finite(abs(solution)))) then
      info = psb_err_internal_error_
      call psb_errpush(info, name, a_err='Nonfinite rescaled solution')
      goto 9999
    end if
    call move_alloc(solution, Y)
    if (residual > tol) info = -1

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure

  module procedure psb_csylvester_blockextended
    character(*), parameter :: method = 'Block EK Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info, s
    real(psb_spk_) :: tail_a, tail_b
    complex(psb_spk_), allocatable :: gram_a(:,:), gram_b(:,:)
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_csylvester_blockextended'

    info = psb_success_
    call psb_erractionsave(err_act)
    if (associated(desc_a)) ctxt = desc_a%get_context()
    if (psb_errstatus_fatal()) then
      info = psb_err_internal_error_
      goto 9999
    end if

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    if (maxit < 1 .or. .not. ieee_is_finite(tol) .or. tol <= 0.0_psb_spk_) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (.not. associated(desc_a) .or. .not. associated(desc_b)) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
      goto 9999
    end if
    if (.not. psb_cmp_ctxt(ctxt, desc_b%get_context())) then
      info = psb_err_context_error_
      call psb_errpush(info, name)
      goto 9999
    end if
    trace_every = 0
    if (present(trace)) trace_every = trace
    if (present(adjoint)) p%op = merge('C', 'T', adjoint)

    call space_a%init(a, u, desc_a, prec_a, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_a, solver=solver_a, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans='N', &
      gram=gram_a)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space_a%init')
      goto 9999
    end if
    call space_b%init(b, v, desc_b, prec_b, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_b, solver=solver_b, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=p%op, &
      gram=gram_b)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space_b%init')
      goto 9999
    end if
    s = space_a%bsize
    call sylvester_rhs(p, space_a%beta, space_b%beta, info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='sylvester_rhs')
      goto 9999
    end if

    call psb_info(ctxt, me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)
    step = 1
    do
      m = space_a%size*s
      n = space_b%size*s
      if (present(iter)) iter = step
      call project_sylvester(p, space_a%H, m, space_b%H, n, solve_info)
      if (solve_info == psb_success_) then
        tail_a = residual_tail(gram_a, p%y)
        if (psb_errstatus_fatal()) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='residual_tail')
          goto 9999
        end if
        tail_b = residual_tail(gram_b, p%yt)
        if (psb_errstatus_fatal()) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err='residual_tail')
          goto 9999
        end if
        p%residual = hypot(p%residual,hypot(tail_a,tail_b)) / p%rhs_norm
      else if (solve_info /= singular_projection) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='project_sylvester')
        goto 9999
      end if
      if (.not. ieee_is_finite(p%residual)) p%residual = huge(tol)
      call psb_max(ctxt, p%residual)
      if (present(err)) err = p%residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. p%residual <= tol) exit
      if (step >= maxit .or. (space_a%breakdown .and. space_b%breakdown)) exit

      ! Retain a completed basis while the other space continues to grow.
      if (.not. space_a%breakdown) call space_a%expand(info, gram_a)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space_a%expand')
        goto 9999
      end if
      if (.not. space_b%breakdown) call space_b%expand(info, gram_b)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space_b%expand')
        goto 9999
      end if
      if (space_a%size*s == m .and. space_b%size*s == n) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    call finish_sylvester(p, solve_info, tol, Y, info)
    if (info > psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='finish_sylvester')
      goto 9999
    end if

    call psb_erractionrestore(err_act)
    return

9999 call psb_error_handler(ctxt, err_act)
    return
  end procedure psb_csylvester_blockextended

end submodule psb_cblockextended_mex_impl
