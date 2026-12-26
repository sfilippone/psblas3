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
submodule (psb_zmex_mod) psb_zextended_mex_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : zzero, psb_mpk_, log_kind => psb_dpk_, psb_info, psb_max, psb_root_, &
    psb_success_, psb_err_invalid_input_, psb_err_from_subroutine_
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: zgemm

contains
  module procedure psb_zlyapunov_extended
    character(*), parameter :: method = 'Extended Lyapunov'
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, step, trace_every, solve_info
    real(psb_dpk_) :: residual, tail_norm
    complex(psb_dpk_), allocatable :: solution(:,:), gram(:,:)
    logical :: hermitian_form

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    info = psb_err_invalid_input_
    if (maxit < 1 .or. .not. ieee_is_finite(tol)) return
    if (tol <= 0.0_psb_dpk_) return
    trace_every = 0
    if (present(trace)) trace_every = trace
    hermitian_form = .false.
    if (present(adjoint)) hermitian_form = adjoint

    call space%init(a, c, desc, prec, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, issym=issym, &
      solver=solver, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=trans, gram=gram)
    if (info /= psb_success_) return
    call psb_info(desc%get_context(), me, np)
    if (trace_every > 0 .and. me == psb_root_) call log_header(method)

    step = 1
    do
      m = space%size
      if (present(iter)) iter = step
      residual = huge(tol)
      ! c = beta*V(:,1). Solve with normalized RHS and restore beta**2 on exit.
      call solve_projected(space%H(1:m,1:m), hermitian_form, reshape([zone], [1,1]), solution, solve_info)
      call psb_max(desc%get_context(), solve_info)
      if (solve_info == psb_success_) then
        tail_norm = residual_tail(gram, solution)
        residual = lyapunov_residual(space%H, solution, reshape([zone],[1,1]), 1.0_psb_dpk_, tail_norm, hermitian_form)
        if (.not. ieee_is_finite(residual)) residual = huge(tol)
        call psb_max(desc%get_context(), residual)
      else if (solve_info /= singular_projection) then
        info = solve_info
        return
      end if
      if (present(err)) err = residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), step, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. residual <= tol) exit
      if (step >= maxit .or. space%breakdown) exit
      call space%expand(info, gram)
      if (info /= psb_success_) return
      if (space%size == m) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      return
    end if

    solution = (solution * space%beta) * space%beta
    if (any(.not. ieee_is_finite(abs(solution)))) info = psb_err_from_subroutine_
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    call move_alloc(solution, Y)
    if (residual > tol) info = -1
  end procedure

  module procedure psb_zsylvester_extended
    character(*), parameter :: method = 'Extended Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info
    real(psb_dpk_) :: tail_a, tail_b
    complex(psb_dpk_), allocatable :: gram_a(:,:), gram_b(:,:)

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    info = psb_err_invalid_input_
    if (maxit < 1 .or. .not. ieee_is_finite(tol)) return
    if (tol <= 0.0_psb_dpk_) return
    if (.not. associated(desc_a) .or. .not. associated(desc_b)) return
    if (.not. psb_cmp_ctxt(desc_a%get_context(), desc_b%get_context())) return
    trace_every = 0
    if (present(trace)) trace_every = trace
    if (present(adjoint)) p%op = merge('C', 'T', adjoint)

    call space_a%init(a, u, desc_a, prec_a, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_a, solver=solver_a, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans='N', &
      gram=gram_a)
    if (info /= psb_success_) return
    call space_b%init(b, v, desc_b, prec_b, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_b, solver=solver_b, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=p%op, &
      gram=gram_b)
    if (info /= psb_success_) return
    call sylvester_rhs(p, reshape([zone*space_a%beta],[1,1]), reshape([zone*space_b%beta],[1,1]), desc_a, info)
    if (info /= psb_success_) return

    call psb_info(desc_a%get_context(), me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)
    step = 1
    do
      m = space_a%size
      n = space_b%size
      if (present(iter)) iter = step
      call project_sylvester(p, space_a%H, m, space_b%H, n, solve_info)
      call psb_max(desc_a%get_context(), solve_info)
      if (solve_info == psb_success_) then
        tail_a = residual_tail(gram_a, p%y)
        tail_b = residual_tail(gram_b, p%yt)
        p%residual = hypot(p%residual,hypot(tail_a,tail_b)) / p%rhs_norm
        if (.not. ieee_is_finite(p%residual)) p%residual = huge(tol)
        call psb_max(desc_a%get_context(), p%residual)
      else if (solve_info == singular_projection) then
        p%residual = huge(tol)
      else
        info = solve_info
        return
      end if
      if (present(err)) err = p%residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. p%residual <= tol) exit
      if (step >= maxit .or. (space_a%breakdown .and. space_b%breakdown)) exit

      ! Retain a completed basis while the other space continues to grow.
      if (.not. space_a%breakdown) call space_a%expand(info, gram_a)
      if (info /= psb_success_) return
      if (.not. space_b%breakdown) call space_b%expand(info, gram_b)
      if (info /= psb_success_) return
      if (space_a%size == m .and. space_b%size == n) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    call finish_sylvester(p, desc_a, solve_info, tol, Y, info)
  end procedure psb_zsylvester_extended

  module procedure residual_tail
    integer(psb_mpk_) :: m, n
    complex(psb_dpk_), allocatable :: gy(:,:)

    m = size(y,1,kind=psb_mpk_)
    n = size(y,2,kind=psb_mpk_)
    allocate(gy(m,n))
    call zgemm('N', 'N', m, n, m, zone, gram, m, y, m, zzero, gy, m)
    tail = sqrt(abs(real(sum(conjg(y)*gy),psb_dpk_)))
  end procedure
end submodule psb_zextended_mex_impl
