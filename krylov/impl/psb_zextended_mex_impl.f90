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
  use psb_base_mod, only : zzero, psb_lpk_, psb_mpk_, log_kind => psb_dpk_, psb_genrm2s, psb_info, psb_max, psb_nrm2, &
    psb_root_, psb_spmm, psb_success_, psb_toupper, psb_err_invalid_input_, psb_err_alloc_dealloc_, psb_err_from_subroutine_
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: zgemm

contains
  module procedure psb_zlyapunov_extended
    character(*), parameter :: method = 'Extended Lyapunov'
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, step, trace_every, solve_info, cached
    real(psb_dpk_) :: residual
    complex(psb_dpk_), allocatable :: solution(:,:), images(:,:)
    character :: trans_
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
    trans_ = 'N'
    if (present(trans)) trans_ = psb_toupper(trans)

    call space%init(a, c, desc, prec, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, issym=issym, &
      solver=solver, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=trans_)
    if (info /= psb_success_) return
    call psb_info(desc%get_context(), me, np)
    if (trace_every > 0 .and. me == psb_root_) call log_header(method)

    step = 1
    cached = 0
    do
      m = space%size
      if (present(iter)) iter = step
      residual = huge(tol)
      ! c = beta*V(:,1). Solve with normalized RHS and restore beta**2 on exit.
      call solve_projected(space%H(1:m,1:m), hermitian_form, reshape([zone], [1,1]), solution, solve_info)
      call psb_max(desc%get_context(), solve_info)
      if (solve_info == psb_success_) then
        call update_images(space, np, images, cached, info, trans_)
        if (info /= psb_success_) return
        call lyapunov_residual(desc, space%V%v, images, space%H, solution, hermitian_form, residual, info)
        if (info /= psb_success_) return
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
      call space%expand(info)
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
    integer(psb_ipk_) :: cached_a, cached_b
    complex(psb_dpk_), allocatable :: images_a(:,:), images_b(:,:)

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
      issym=issym_a, solver=solver_a, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans='N')
    if (info /= psb_success_) return
    call space_b%init(b, v, desc_b, prec_b, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_b, solver=solver_b, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=p%op)
    if (info /= psb_success_) return
    call sylvester_rhs(p, reshape([zone*space_a%beta],[1,1]), reshape([zone*space_b%beta],[1,1]), desc_a, info)
    if (info /= psb_success_) return
    cached_a = 0
    cached_b = 0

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
        call update_images(space_a, np, images_a, cached_a, info, 'N')
        if (info /= psb_success_) return
        call residual_tail(desc_a, space_a%V%v, images_a, p%y, p%hy, tail_a, info)
        if (info /= psb_success_) return
        call update_images(space_b, np, images_b, cached_b, info, p%op)
        if (info /= psb_success_) return
        call residual_tail(desc_b, space_b%V%v, images_b, p%yt, p%gyt, tail_b, info)
        if (info /= psb_success_) return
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
  end procedure psb_zsylvester_extended

  subroutine update_images(space, np, images, cached, info, trans)
    type(psb_z_extended_krylov_type), intent(in) :: space
    integer(psb_mpk_), intent(in) :: np
    complex(psb_dpk_), allocatable, intent(inout) :: images(:,:)
    integer(psb_ipk_), intent(inout) :: cached
    integer(psb_ipk_), intent(out) :: info
    character, intent(in) :: trans
    complex(psb_dpk_), allocatable :: grown(:,:), input(:,:), work(:)
    integer(psb_ipk_) :: capacity, nc, first, last, m

    info = psb_success_
    m = space%size
    if (m == cached) return
    nc = space%desc%get_local_cols()
    capacity = 0
    if (allocated(images)) capacity = size(images,2,kind=psb_ipk_)
    if (m > capacity) then
      allocate(grown(nc,space%maxdim), stat=info)
      call check_allocation(space%desc, info)
      if (info /= psb_success_) return
      if (cached > 0) grown(:,1:cached) = images(:,1:cached)
      call move_alloc(grown, images)
    end if

    allocate(input(nc,2), work(max(1_psb_lpk_,2_psb_lpk_*nc)), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    ! Apply op(A) only to columns added since the last residual evaluation.
    do first = cached+1, m, 2
      last = min(first+1,m)
      input(:,1:last-first+1) = space%V%v(:,first:last)
      images(:,first:last) = zzero
      call psb_spmm(zone, space%a, input(:,1:last-first+1), zzero, images(:,first:last), space%desc, &
        info, trans=trans, work=work, doswap=np > 1)
      call psb_max(space%desc%get_context(), info)
      if (info /= psb_success_) return
    end do
    cached = m
  end subroutine update_images

  subroutine lyapunov_residual(desc, v, av, h, y, adjoint, norm, info)
    type(psb_desc_type), intent(in) :: desc
    complex(psb_dpk_), contiguous, intent(in) :: v(:,:), av(:,:), h(:,:), y(:,:)
    logical, intent(in) :: adjoint
    real(psb_dpk_), intent(out) :: norm
    integer(psb_ipk_), intent(out) :: info
    integer(psb_mpk_) :: m
    complex(psb_dpk_), allocatable :: hy(:,:)
    real(psb_dpk_) :: tail

    m = size(y,1,kind=psb_mpk_)
    allocate(hy(m,m), stat=info)
    call check_allocation(desc, info)
    if (info /= psb_success_) return
    call zgemm('N', 'N', m, m, m, zone, h, size(h,1,kind=psb_mpk_), y, m, zzero, hy, m)

    call residual_tail(desc, v, av, y, hy, tail, info)
    if (info /= psb_success_) return
    if (adjoint) then
      hy = hy + transpose(conjg(hy))
    else
      hy = hy + transpose(hy)
    end if
    hy(1,1) = hy(1,1) + zone
    norm = hypot(norm2(abs(hy)),sqrt(2.0_psb_dpk_)*tail)
  end subroutine lyapunov_residual

  subroutine residual_tail(desc, v, av, y, hy, tail, info)
    type(psb_desc_type), intent(in) :: desc
    complex(psb_dpk_), contiguous, intent(in) :: v(:,:), av(:,:), y(:,:), hy(:,:)
    real(psb_dpk_), intent(out) :: tail
    integer(psb_ipk_), intent(out) :: info
    integer(psb_mpk_), parameter :: panel_width = 8
    integer(psb_mpk_) :: m, n, first, last, width, nr
    complex(psb_dpk_), allocatable :: panel(:,:)
    real(psb_dpk_) :: panel_norm

    m = size(y,1,kind=psb_mpk_)
    n = size(y,2,kind=psb_mpk_)
    nr = int(desc%get_local_rows(),psb_mpk_)
    allocate(panel(nr,min(n,panel_width)), stat=info)
    call check_allocation(desc, info)
    if (info /= psb_success_) return

    ! Simoncini's residual identity separates the projected equation from
    ! F*Y, where F = op(A)*V - V*H. Evaluate the latter with all basis columns
    ! so that inexact inverse solves do not hide residual contributions.
    tail = 0.0_psb_dpk_
    if (nr > 0) then
      do first = 1, n, panel_width
        last = min(first+panel_width-1,n)
        width = last-first+1
        call zgemm('N', 'N', nr, width, m, zone, av, size(av,1,kind=psb_mpk_), &
          y(:,first:last), m, zzero, panel, nr)
        call zgemm('N', 'N', nr, width, m, -zone, v, size(v,1,kind=psb_mpk_), &
          hy(:,first:last), m, zone, panel, nr)
        call psb_genrm2s(panel_norm, panel(:,1:width), desc, global=.false.)
        tail = hypot(tail,panel_norm)
      end do
    end if
    call psb_nrm2(desc%get_context(), tail)
  end subroutine residual_tail

  subroutine check_allocation(desc, info)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(inout) :: info

    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
  end subroutine check_allocation
end submodule psb_zextended_mex_impl
