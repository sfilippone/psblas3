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
submodule (psb_cmex_mod) psb_cmex_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : czero, psb_mpk_, log_kind => psb_dpk_, psb_info, psb_max, psb_success_, &
    psb_err_invalid_input_, psb_err_alloc_dealloc_, psb_err_from_subroutine_, psb_err_from_subroutine_ai_
  use psb_base_mod, only : psb_ctxt_type, psb_erractionsave, psb_erractionrestore, psb_errstatus_fatal, &
    psb_err_internal_error_, psb_err_context_error_, psb_errpush, psb_error_handler
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: cgemm

contains
  module procedure psb_clyapunov
    character(*), parameter :: method = 'Lyapunov'
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, trace_every, solve_info
    real(psb_spk_) :: residual, tail_norm
    complex(psb_spk_), allocatable :: solution(:,:)
    logical :: hermitian_form
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_clyapunov'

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

    call space%init(a, c, desc, info, maxdim=min(8_psb_ipk_,maxit), issym=issym)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space%init')
      goto 9999
    end if
    call psb_info(ctxt, me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)

    do
      m = space%size
      if (present(iter)) iter = m
      residual = huge(tol)
      ! Solve for the normalized RHS -e_1 e_1^T. Restore ||c||_2**2 on output.
      call solve_projected(space%H(1:m,1:m), hermitian_form, reshape([cone], [1,1]), solution, solve_info)
      if (solve_info == psb_success_) then
        ! Arnoldi/Lanczos leaves one coupling outside the projected equation.
        tail_norm = space%get_residual_norm() * norm2(abs(solution(m,:)))
        residual = lyapunov_residual(space%H, solution, reshape([cone],[1,1]), 1.0_psb_spk_, tail_norm, hermitian_form)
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
        call log_conv(method, int(me,psb_ipk_), m, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. residual <= tol) exit
      if (m >= maxit .or. space%breakdown) exit
      call space%expand(info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space%expand')
        goto 9999
      end if
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), m, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='solve_projected')
      goto 9999
    end if

    solution = (solution * space%beta) * space%beta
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

  module procedure psb_csylvester
    character(*), parameter :: method = 'Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info
    real(psb_spk_) :: tail_a, tail_b
    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: err_act
    character(len=*), parameter :: name = 'psb_csylvester'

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

    call space_a%init(a, u, desc_a, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_a, trans='N')
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space_a%init')
      goto 9999
    end if
    call space_b%init(b, v, desc_b, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_b, trans=p%op)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='space_b%init')
      goto 9999
    end if
    call sylvester_rhs(p, reshape([cone*space_a%beta],[1,1]), reshape([cone*space_b%beta],[1,1]), info)
    if (info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='sylvester_rhs')
      goto 9999
    end if

    call psb_info(ctxt, me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)
    step = 1
    do
      m = space_a%size
      n = space_b%size
      if (present(iter)) iter = step
      call project_sylvester(p, space_a%H, m, space_b%H, n, solve_info)
      if (solve_info == psb_success_) then
        tail_a = space_a%get_residual_norm() * norm2(abs(p%y(m,:)))
        tail_b = space_b%get_residual_norm() * norm2(abs(p%yt(n,:)))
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
      if (.not. space_a%breakdown) call space_a%expand(info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space_a%expand')
        goto 9999
      end if
      if (.not. space_b%breakdown) call space_b%expand(info)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='space_b%expand')
        goto 9999
      end if
      if (space_a%size == m .and. space_b%size == n) exit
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
  end procedure psb_csylvester

  module procedure sylvester_rhs
    integer(psb_mpk_) :: s
    character(len=*), parameter :: name = 'sylvester_rhs'

    ! U = P_1 beta_a, V = Q_1 beta_b. Only the leading s-by-s block
    ! of the projected RHS is nonzero. Scale the two factors separately.
    info = psb_err_invalid_input_
    if (size(beta_a,1) /= size(beta_b,1)) then
      call psb_errpush(info, name)
      return
    end if
    p%scale_a = maxval(abs(beta_a))
    p%scale_b = maxval(abs(beta_b))
    if (.not. ieee_is_finite(p%scale_a) .or. .not. ieee_is_finite(p%scale_b)) then
      call psb_errpush(info, name)
      return
    end if
    if (min(p%scale_a,p%scale_b) <= 0.0_psb_spk_) then
      call psb_errpush(info, name)
      return
    end if
    s = size(beta_a,1,kind=psb_mpk_)
    allocate(p%rhs(s,s), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call cgemm('N', p%op, s, s, s, cone, beta_a/p%scale_a, s, beta_b/p%scale_b, s, czero, p%rhs, s)
    p%rhs_norm = norm2(abs(p%rhs))
    if (.not. ieee_is_finite(p%rhs_norm) .or. p%rhs_norm <= 0.0_psb_spk_) then
      info = psb_err_invalid_input_
      call psb_errpush(info, name)
    end if
  end procedure sylvester_rhs

  module procedure project_sylvester
    character(len=*), parameter :: name = 'project_sylvester'
    integer(psb_mpk_) :: m, n, s, lapack_info
    complex(psb_spk_), allocatable :: ta(:,:), tb(:,:), qa(:,:), qb(:,:), reduced(:,:)
    real(psb_spk_) :: scale
    external :: ctrsyl

    p%residual = huge(p%residual)

    ! Simoncini, Section 4.4.1, Algorithm 5. H projects A and G projects
    ! op(B), hence the small equation is H Y + Y op(G) = -E_a rhs E_b^T.
    info = psb_err_invalid_input_
    if (max(dim_a,dim_b) > huge(m)/3) then
      call psb_errpush(info, name)
      return
    end if
    m = int(dim_a,psb_mpk_)
    n = int(dim_b,psb_mpk_)
    s = size(p%rhs,1,kind=psb_mpk_)
    if (allocated(p%y)) deallocate(p%y, p%yt)
    allocate(ta(m,m), qa(m,m), tb(n,n), qb(n,n), p%y(m,n), p%yt(n,m), reduced(m,n), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    ta = h(1:m,1:m)
    if (p%op == 'C') then
      tb = transpose(conjg(g(1:n,1:n)))
    else
      tb = transpose(g(1:n,1:n))
    end if
    call schur_form(ta, qa, info)
    if (info /= psb_success_) return
    call schur_form(tb, qb, info)
    if (info /= psb_success_) return

    ! Transform just the leading RHS block into the two Schur bases.
    call cgemm('C', 'N', m, s, s, cone, qa, m, p%rhs, s, czero, reduced, m)
    call cgemm('N', 'N', m, n, s, -cone, reduced, m, qb, n, czero, p%y, m)
    call ctrsyl('N', 'N', 1_psb_mpk_, m, n, ta, m, tb, n, p%y, m, scale, lapack_info)
    if (lapack_info == 1) then
      info = singular_projection
      return
    else if (lapack_info /= 0 .or. scale <= 0.0_psb_spk_) then
      info = psb_err_from_subroutine_ai_
      call psb_errpush(info, name, a_err='ctrsyl', m_err=[lapack_info])
      return
    end if
    call cgemm('N', 'N', m, n, m, cone, qa, m, p%y, m, czero, reduced, m)
    call cgemm('N', 'C', m, n, n, cone, reduced, m, qb, n, czero, p%y, m)
    p%y = p%y / scale
    if (any(.not. ieee_is_finite(abs(p%y)))) then
      info = psb_err_internal_error_
      call psb_errpush(info, name, a_err='Nonfinite projected solution')
      return
    end if

    ! Form the projected residual. The other two
    ! orthogonal residual terms are (A P - P H) Y and (op(B) Q - Q G) op(Y).
    if (p%op == 'C') then
      p%yt = transpose(conjg(p%y))
    else
      p%yt = transpose(p%y)
    end if
    call cgemm('N', 'N', m, n, m, cone, h, size(h,1,kind=psb_mpk_), p%y, m, czero, reduced, m)
    call cgemm('N', p%op, m, n, n, cone, p%y, m, g, size(g,1,kind=psb_mpk_), cone, reduced, m)
    reduced(1:s,1:s) = reduced(1:s,1:s) + p%rhs
    p%residual = norm2(abs(reduced))
  end procedure project_sylvester

  module procedure finish_sylvester
    character(len=*), parameter :: name = 'finish_sylvester'

    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err='project_sylvester')
      return
    end if
    info = psb_success_
    p%y = (p%y * p%scale_a) * p%scale_b
    if (any(.not. ieee_is_finite(abs(p%y)))) then
      info = psb_err_internal_error_
      call psb_errpush(info, name, a_err='Nonfinite rescaled solution')
      return
    end if
    call move_alloc(p%y, Y)
    if (p%residual > tol) info = -1
  end procedure finish_sylvester

  subroutine schur_form(t, q, info)
    complex(psb_spk_), contiguous, intent(inout) :: t(:,:)
    complex(psb_spk_), contiguous, intent(out) :: q(:,:)
    integer(psb_ipk_), intent(out) :: info
    integer(psb_mpk_) :: m, lwork, selected, lapack_info
    complex(psb_spk_), allocatable :: work(:), eigenvalues(:)
    real(psb_spk_), allocatable :: realwork(:)
    logical :: bwork(1)
    external :: cgees
    character(len=*), parameter :: name = 'schur_form'

    m = size(t,1,kind=psb_mpk_)
    lwork = 3*m
    allocate(eigenvalues(m), work(lwork), realwork(m), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    call cgees('V', 'N', select_none, m, t, m, selected, eigenvalues, q, m, work, lwork, realwork, bwork, lapack_info)
    if (lapack_info /= 0) then
      info = psb_err_from_subroutine_ai_
      call psb_errpush(info, name, a_err='cgees', m_err=[lapack_info])
    end if
  end subroutine schur_form

  module procedure lyapunov_residual
    integer(psb_ipk_) :: info
    integer(psb_mpk_) :: m, b
    complex(psb_spk_), allocatable :: hy(:,:)

    m = size(y,1,kind=psb_mpk_)
    b = size(rhs,1,kind=psb_mpk_)
    allocate(hy(m,m), stat=info)
    if (info /= psb_success_) then
      residual = huge(residual)
      call psb_errpush(psb_err_alloc_dealloc_, 'lyapunov_residual')
      return
    end if
    call cgemm('N', 'N', m, m, m, cone, h, size(h,1,kind=psb_mpk_), y, m, czero, hy, m)
    if (adjoint) then
      hy = hy + transpose(conjg(hy))
    else
      hy = hy + transpose(hy)
    end if
    hy(1:b,1:b) = hy(1:b,1:b) + rhs
    ! The two off-diagonal blocks of the continuous-time residual have equal norms.
    residual = hypot(norm2(abs(hy)),sqrt(2.0_psb_spk_)*tail) / rhs_norm
  end procedure

  module procedure solve_projected
    character(len=*), parameter :: name = 'solve_projected'
    integer(psb_mpk_) :: m, b, nrhs, lapack_info
    complex(psb_spk_), allocatable :: t(:,:), q(:,:), schur_rhs(:,:)
    real(psb_spk_) :: scale
    character :: right_op
    external :: ctrsyl

    info = psb_err_invalid_input_
    if (size(h,1,kind=psb_ipk_) > huge(m)/3) then
      call psb_errpush(info, name)
      return
    end if
    m = size(h,1,kind=psb_mpk_)
    b = size(rhs_factor,1,kind=psb_mpk_)
    nrhs = size(rhs_factor,2,kind=psb_mpk_)
    allocate(t(m,m), q(m,m), solution(m,m), schur_rhs(m,nrhs), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      call psb_errpush(info, name)
      return
    end if
    t = h
    call schur_form(t, q, info)
    if (info /= psb_success_) return

    right_op = merge('C', 'T', adjoint)
    call cgemm('C', 'N', m, nrhs, b, cone, q, m, rhs_factor, b, czero, schur_rhs, m)
    call cgemm('N', right_op, m, m, nrhs, -cone, schur_rhs, m, schur_rhs, m, czero, solution, m)
    if (adjoint) then
      call ctrsyl('N', 'C', 1_psb_mpk_, m, m, t, m, t, m, solution, m, scale, lapack_info)
    else
      call ctrsyl('N', 'C', 1_psb_mpk_, m, m, t, m, conjg(t), m, solution, m, scale, lapack_info)
    end if
    ! A singular small equation can become solvable after another expansion.
    if (lapack_info == 1) then
      info = singular_projection
      return
    else if (lapack_info /= 0 .or. scale <= 0.0_psb_spk_) then
      info = psb_err_from_subroutine_ai_
      call psb_errpush(info, name, a_err='ctrsyl', m_err=[lapack_info])
      return
    end if

    ! Reuse the Schur form storage for the intermediate Q*solution.
    call cgemm('N', 'N', m, m, m, cone, q, m, solution, m, czero, t, m)
    call cgemm('N', right_op, m, m, m, cone, t, m, q, m, czero, solution, m)
    solution = solution / scale
    if (adjoint) then
      solution = 0.5_psb_spk_ * solution + 0.5_psb_spk_ * transpose(conjg(solution))
    else
      solution = 0.5_psb_spk_ * solution + 0.5_psb_spk_ * transpose(solution)
    end if
    if (any(.not. ieee_is_finite(abs(solution)))) then
      info = psb_err_internal_error_
      call psb_errpush(info, name, a_err='Nonfinite projected solution')
    end if
  end procedure solve_projected

  logical function select_none(w)
    complex(psb_spk_), intent(in) :: w
    ! GEES requires a selector argument even when sorting is disabled.
    select_none = .false.
  end function select_none
end submodule psb_cmex_impl
