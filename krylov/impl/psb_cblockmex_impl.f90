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
submodule (psb_cmex_mod) psb_cblockmex_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : czero, psb_mpk_, log_kind => psb_dpk_, psb_info, psb_max, psb_success_, &
    psb_err_invalid_input_, psb_err_alloc_dealloc_, psb_err_from_subroutine_
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: cgemm

contains
  module procedure psb_clyapunov_block
    character(*), parameter :: method = 'Block Lyapunov'
    integer(psb_mpk_) :: me, np, blas_b, blas_m
    integer(psb_ipk_) :: b, k, m, first, trace_every, solve_info
    real(psb_spk_) :: scale, rhs_norm, residual, tail_norm
    complex(psb_spk_), allocatable :: factor(:,:), rhs(:,:), solution(:,:), reduced_residual(:,:)
    logical :: hermitian_form

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    info = psb_err_invalid_input_
    if (maxit < 1 .or. .not. ieee_is_finite(tol)) return
    if (tol <= 0.0_psb_spk_) return
    trace_every = 0
    if (present(trace)) trace_every = trace
    hermitian_form = .false.
    if (present(adjoint)) hermitian_form = adjoint

    call space%init(a, c, desc, info, maxdim=min(8_psb_ipk_,maxit), issym=issym)
    if (info /= psb_success_) return
    b = space%bsize
    blas_b = int(b,psb_mpk_)
    allocate(factor(b,b), rhs(b,b), stat=info)
    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return

    ! C = V_1 * beta. The projected RHS has only one nonzero block.
    ! Scale beta before forming its product to keep the residual relative.
    scale = maxval(abs(space%beta))
    if (scale <= 0.0_psb_spk_ .or. .not. ieee_is_finite(scale)) then
      info = psb_err_invalid_input_
      return
    end if
    factor = space%beta / scale
    call cgemm('N', merge('C', 'T', hermitian_form), blas_b, blas_b, blas_b, cone, &
      factor, blas_b, factor, blas_b, czero, rhs, blas_b)
    rhs_norm = norm2(abs(rhs))
    if (rhs_norm <= 0.0_psb_spk_ .or. .not. ieee_is_finite(rhs_norm)) then
      info = psb_err_invalid_input_
      return
    end if

    call psb_info(desc%get_context(), me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)
    do
      k = space%size
      m = k*b
      first = m-b+1
      if (present(iter)) iter = k
      residual = huge(tol)
      call solve_projected(space%H(1:m,1:m), hermitian_form, factor, solution, solve_info)
      call psb_max(desc%get_context(), solve_info)
      if (solve_info == psb_success_) then
        allocate(reduced_residual(m,m), stat=info)
        if (info /= psb_success_) info = psb_err_alloc_dealloc_
        call psb_max(desc%get_context(), info)
        if (info /= psb_success_) return
        blas_m = int(m,psb_mpk_)
        call cgemm('N', 'N', blas_m, blas_m, blas_m, cone, space%H, size(space%H,1,kind=psb_mpk_), &
          solution, blas_m, czero, reduced_residual, blas_m)
        if (hermitian_form) then
          reduced_residual = reduced_residual + transpose(conjg(reduced_residual))
        else
          reduced_residual = reduced_residual + transpose(reduced_residual)
        end if
        reduced_residual(1:b,1:b) = reduced_residual(1:b,1:b) + rhs
        ! The off-subspace terms use W*Y_last and its transpose or adjoint,
        ! where W is the unnormalized residual of the last basis block.
        tail_norm = space%get_residual_norm(solution(first:m,:))
        residual = hypot(norm2(abs(reduced_residual)), sqrt(2.0_psb_spk_)*tail_norm) / rhs_norm
        deallocate(reduced_residual)
        if (.not. ieee_is_finite(residual)) residual = huge(tol)
        call psb_max(desc%get_context(), residual)
      else if (solve_info /= singular_projection) then
        info = solve_info
        return
      end if
      if (present(err)) err = residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), k, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. residual <= tol) exit
      if (k >= maxit .or. space%breakdown) exit
      call space%expand(info)
      if (info /= psb_success_) return
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), k, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      return
    end if

    solution = (solution * scale) * scale
    if (any(.not. ieee_is_finite(abs(solution)))) info = psb_err_from_subroutine_
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    call move_alloc(solution, Y)
    if (residual > tol) info = -1
  end procedure

  module procedure psb_csylvester_block
    character(*), parameter :: method = 'Block Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info, s
    real(psb_spk_) :: tail_a, tail_b

    if (present(iter)) iter = 0
    if (present(err)) err = huge(tol)
    info = psb_err_invalid_input_
    if (maxit < 1 .or. .not. ieee_is_finite(tol)) return
    if (tol <= 0.0_psb_spk_) return
    if (.not. associated(desc_a) .or. .not. associated(desc_b)) return
    if (.not. psb_cmp_ctxt(desc_a%get_context(), desc_b%get_context())) return
    trace_every = 0
    if (present(trace)) trace_every = trace
    if (present(adjoint)) p%op = merge('C', 'T', adjoint)

    call space_a%init(a, u, desc_a, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_a, trans='N')
    if (info /= psb_success_) return
    call space_b%init(b, v, desc_b, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_b, trans=p%op)
    if (info /= psb_success_) return
    s = space_a%bsize
    call sylvester_rhs(p, space_a%beta, space_b%beta, desc_a, info)
    if (info /= psb_success_) return

    call psb_info(desc_a%get_context(), me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)
    step = 1
    do
      m = space_a%size*s
      n = space_b%size*s
      if (present(iter)) iter = step
      call project_sylvester(p, space_a%H, m, space_b%H, n, solve_info)
      call psb_max(desc_a%get_context(), solve_info)
      if (solve_info == psb_success_) then
        tail_a = space_a%get_residual_norm(p%y(m-s+1:m,:))
        tail_b = space_b%get_residual_norm(p%yt(n-s+1:n,:))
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
      if (.not. space_a%breakdown) call space_a%expand(info)
      if (info /= psb_success_) return
      if (.not. space_b%breakdown) call space_b%expand(info)
      if (info /= psb_success_) return
      if (space_a%size*s == m .and. space_b%size*s == n) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    call finish_sylvester(p, desc_a, solve_info, tol, Y, info)
  end procedure psb_csylvester_block

end submodule psb_cblockmex_impl
