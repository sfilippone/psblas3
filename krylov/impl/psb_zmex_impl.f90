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
submodule (psb_zmex_mod) psb_zmex_impl
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod, only : zzero, psb_mpk_, log_kind => psb_dpk_, psb_info, psb_max, psb_success_, &
    psb_err_invalid_input_, psb_err_alloc_dealloc_, psb_err_from_subroutine_
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: zgemm

contains
  module procedure psb_zlyapunov
    character(*), parameter :: method = 'Lyapunov'
    integer(psb_mpk_) :: me, np, blas_m
    integer(psb_ipk_) :: m, trace_every, solve_info
    real(psb_dpk_) :: residual
    complex(psb_dpk_), allocatable :: solution(:,:), reduced_residual(:,:)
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

    call space%init(a, c, desc, info, maxdim=min(8_psb_ipk_,maxit), issym=issym)
    if (info /= psb_success_) return
    call psb_info(desc%get_context(), me, np)
    if (trace_every > 0 .and. me == 0) call log_header(method)

    do
      m = space%size
      if (present(iter)) iter = m
      residual = huge(tol)
      ! Solve for the normalized RHS -e_1 e_1^T. Restore ||c||_2**2 on output.
      call solve_projected(space%H(1:m,1:m), hermitian_form, reshape([zone], [1,1]), solution, solve_info)
      call psb_max(desc%get_context(), solve_info)
      if (solve_info == psb_success_) then
        allocate(reduced_residual(m,m), stat=info)
        if (info /= psb_success_) info = psb_err_alloc_dealloc_
        call psb_max(desc%get_context(), info)
        if (info /= psb_success_) return
        blas_m = int(m,psb_mpk_)
        call zgemm('N', 'N', blas_m, blas_m, blas_m, zone, space%H, size(space%H,1,kind=psb_mpk_), &
          solution, blas_m, zzero, reduced_residual, blas_m)
        if (hermitian_form) then
          reduced_residual = reduced_residual + transpose(conjg(reduced_residual))
        else
          reduced_residual = reduced_residual + transpose(reduced_residual)
        end if
        reduced_residual(1,1) = reduced_residual(1,1) + 1
        ! Arnoldi/Lanczos leaves one coupling outside the projected equation.
        residual = hypot(norm2(norm2(abs(reduced_residual),dim=1)), &
          sqrt(2.0_psb_dpk_) * (space%get_residual_norm() * norm2(abs(solution(m,:)))))
        deallocate(reduced_residual)
        if (.not. ieee_is_finite(residual)) residual = huge(tol)
        call psb_max(desc%get_context(), residual)
      else if (solve_info /= singular_projection) then
        info = solve_info
        return
      end if
      if (present(err)) err = residual
      if (trace_every > 0) &
        call log_conv(method, int(me,psb_ipk_), m, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
      if (solve_info == psb_success_ .and. residual <= tol) exit
      if (m >= maxit .or. space%breakdown) exit
      call space%expand(info)
      if (info /= psb_success_) return
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), m, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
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

  module procedure psb_zsylvester
    character(*), parameter :: method = 'Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info
    real(psb_dpk_) :: tail_a, tail_b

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

    call space_a%init(a, u, desc_a, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_a, trans='N')
    if (info /= psb_success_) return
    call space_b%init(b, v, desc_b, info, maxdim=min(8_psb_ipk_,maxit), issym=issym_b, trans=p%op)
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
        tail_a = space_a%get_residual_norm() * norm2(abs(p%y(m,:)))
        tail_b = space_b%get_residual_norm() * norm2(abs(p%yt(n,:)))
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
      if (space_a%size == m .and. space_b%size == n) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    call finish_sylvester(p, desc_a, solve_info, tol, Y, info)
  end procedure psb_zsylvester

  module procedure sylvester_rhs
    integer(psb_mpk_) :: s

    ! U = P_1 beta_a, V = Q_1 beta_b. Only the leading s-by-s block
    ! of the projected RHS is nonzero. Scale the two factors separately.
    info = psb_err_invalid_input_
    if (size(beta_a,1) /= size(beta_b,1)) return
    p%scale_a = maxval(abs(beta_a))
    p%scale_b = maxval(abs(beta_b))
    if (.not. ieee_is_finite(p%scale_a) .or. .not. ieee_is_finite(p%scale_b)) return
    if (min(p%scale_a,p%scale_b) <= 0.0_psb_dpk_) return
    s = size(beta_a,1,kind=psb_mpk_)
    allocate(p%rhs(s,s), stat=info)
    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    call zgemm('N', p%op, s, s, s, zone, beta_a/p%scale_a, s, beta_b/p%scale_b, s, zzero, p%rhs, s)
    p%rhs_norm = norm2(abs(p%rhs))
    if (.not. ieee_is_finite(p%rhs_norm) .or. p%rhs_norm <= 0.0_psb_dpk_) info = psb_err_invalid_input_
  end procedure sylvester_rhs

  module procedure project_sylvester
    integer(psb_mpk_) :: m, n, s, lapack_info
    complex(psb_dpk_), allocatable :: ta(:,:), tb(:,:), qa(:,:), qb(:,:), reduced(:,:)
    real(psb_dpk_) :: scale
    external :: ztrsyl

    ! Simoncini, Section 4.4.1, Algorithm 5. H projects A and G projects
    ! op(B), hence the small equation is H Y + Y op(G) = -E_a rhs E_b^T.
    info = psb_err_invalid_input_
    if (max(dim_a,dim_b) > huge(m)/3) return
    m = int(dim_a,psb_mpk_)
    n = int(dim_b,psb_mpk_)
    s = size(p%rhs,1,kind=psb_mpk_)
    if (allocated(p%y)) deallocate(p%y, p%yt, p%hy, p%gyt)
    allocate(ta(m,m), qa(m,m), tb(n,n), qb(n,n), p%y(m,n), p%yt(n,m), p%hy(m,n), p%gyt(n,m), reduced(m,n), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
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
    call zgemm('C', 'N', m, s, s, zone, qa, m, p%rhs, s, zzero, p%hy, m)
    call zgemm('N', 'N', m, n, s, -zone, p%hy, m, qb, n, zzero, p%y, m)
    call ztrsyl('N', 'N', 1_psb_mpk_, m, n, ta, m, tb, n, p%y, m, scale, lapack_info)
    if (lapack_info == 1) then
      info = singular_projection
      return
    else if (lapack_info /= 0 .or. scale <= 0.0_psb_dpk_) then
      info = psb_err_from_subroutine_
      return
    end if
    call zgemm('N', 'N', m, n, m, zone, qa, m, p%y, m, zzero, p%hy, m)
    call zgemm('N', 'C', m, n, n, zone, p%hy, m, qb, n, zzero, p%y, m)
    p%y = p%y / scale
    if (any(.not. ieee_is_finite(abs(p%y)))) then
      info = psb_err_from_subroutine_
      return
    end if

    ! Retain both products for the extended residuals. The other two
    ! orthogonal residual terms are (A P - P H) Y and (op(B) Q - Q G) op(Y).
    if (p%op == 'C') then
      p%yt = transpose(conjg(p%y))
    else
      p%yt = transpose(p%y)
    end if
    call zgemm('N', 'N', m, n, m, zone, h, size(h,1,kind=psb_mpk_), p%y, m, zzero, p%hy, m)
    call zgemm('N', 'N', n, m, n, zone, g, size(g,1,kind=psb_mpk_), p%yt, n, zzero, p%gyt, n)
    if (p%op == 'C') then
      reduced = p%hy + transpose(conjg(p%gyt))
    else
      reduced = p%hy + transpose(p%gyt)
    end if
    reduced(1:s,1:s) = reduced(1:s,1:s) + p%rhs
    p%residual = norm2(abs(reduced))
  end procedure project_sylvester

  module procedure finish_sylvester
    if (solve_info /= psb_success_) then
      info = psb_err_from_subroutine_
      return
    end if
    info = psb_success_
    p%y = (p%y * p%scale_a) * p%scale_b
    if (any(.not. ieee_is_finite(abs(p%y)))) info = psb_err_from_subroutine_
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    call move_alloc(p%y, Y)
    if (p%residual > tol) info = -1
  end procedure finish_sylvester

  subroutine schur_form(t, q, info)
    complex(psb_dpk_), contiguous, intent(inout) :: t(:,:)
    complex(psb_dpk_), contiguous, intent(out) :: q(:,:)
    integer(psb_ipk_), intent(out) :: info
    integer(psb_mpk_) :: m, lwork, selected, lapack_info
    complex(psb_dpk_), allocatable :: work(:), eigenvalues(:)
    real(psb_dpk_), allocatable :: realwork(:)
    logical :: bwork(1)
    external :: zgees

    m = size(t,1,kind=psb_mpk_)
    lwork = 3*m
    allocate(eigenvalues(m), work(lwork), realwork(m), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      return
    end if
    call zgees('V', 'N', select_none, m, t, m, selected, eigenvalues, q, m, work, lwork, realwork, bwork, lapack_info)
    if (lapack_info /= 0) then
      info = psb_err_from_subroutine_
      return
    end if
  end subroutine schur_form

  module procedure solve_projected
    integer(psb_mpk_) :: m, b, nrhs, lapack_info
    complex(psb_dpk_), allocatable :: t(:,:), q(:,:), schur_rhs(:,:)
    real(psb_dpk_) :: scale
    character :: right_op
    external :: ztrsyl

    info = psb_err_invalid_input_
    if (size(h,1,kind=psb_ipk_) > huge(m)/3) return
    m = size(h,1,kind=psb_mpk_)
    b = size(rhs_factor,1,kind=psb_mpk_)
    nrhs = size(rhs_factor,2,kind=psb_mpk_)
    allocate(t(m,m), q(m,m), solution(m,m), schur_rhs(m,nrhs), stat=info)
    if (info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      return
    end if
    t = h
    call schur_form(t, q, info)
    if (info /= psb_success_) return

    right_op = merge('C', 'T', adjoint)
    call zgemm('C', 'N', m, nrhs, b, zone, q, m, rhs_factor, b, zzero, schur_rhs, m)
    call zgemm('N', right_op, m, m, nrhs, -zone, schur_rhs, m, schur_rhs, m, zzero, solution, m)
    if (adjoint) then
      call ztrsyl('N', 'C', 1_psb_mpk_, m, m, t, m, t, m, solution, m, scale, lapack_info)
    else
      call ztrsyl('N', 'C', 1_psb_mpk_, m, m, t, m, conjg(t), m, solution, m, scale, lapack_info)
    end if
    ! A singular small equation can become solvable after another expansion.
    if (lapack_info == 1) then
      info = singular_projection
      return
    else if (lapack_info /= 0 .or. scale <= 0.0_psb_dpk_) then
      info = psb_err_from_subroutine_
      return
    end if

    ! Reuse the Schur form storage for the intermediate Q*solution.
    call zgemm('N', 'N', m, m, m, zone, q, m, solution, m, zzero, t, m)
    call zgemm('N', right_op, m, m, m, zone, t, m, q, m, zzero, solution, m)
    solution = solution / scale
    if (adjoint) then
      solution = 0.5_psb_dpk_ * solution + 0.5_psb_dpk_ * transpose(conjg(solution))
    else
      solution = 0.5_psb_dpk_ * solution + 0.5_psb_dpk_ * transpose(solution)
    end if
    if (any(.not. ieee_is_finite(abs(solution)))) info = psb_err_from_subroutine_
  end procedure solve_projected

  logical function select_none(w)
    complex(psb_dpk_), intent(in) :: w
    ! GEES requires a selector argument even when sorting is disabled.
    select_none = .false.
  end function select_none
end submodule psb_zmex_impl
