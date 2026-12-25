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
  use psb_base_mod, only : czero, psb_mpk_, log_kind => psb_dpk_, psb_genrm2, psb_info, psb_max, psb_nrm2, &
    psb_geasb, psb_geaxpby, psb_root_, psb_spmm, psb_success_, psb_toupper, psb_err_invalid_input_, &
    psb_err_alloc_dealloc_, psb_err_from_subroutine_
  use psb_base_linsolve_conv_mod, only : log_header, log_conv, log_end
  implicit none
  external :: cgemm

contains
  module procedure psb_clyapunov_blockextended
    character(*), parameter :: method = 'Block EK Lyapunov'
    integer(psb_mpk_) :: me, np, blas_b
    integer(psb_ipk_) :: b, k, m, step, trace_every, solve_info, cached
    real(psb_spk_) :: scale, rhs_norm, residual
    complex(psb_spk_), allocatable :: factor(:,:), rhs(:,:), solution(:,:)
    type(psb_c_multivect_type), allocatable :: images(:)
    type(psb_c_multivect_type) :: panel
    character :: trans_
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
    trans_ = 'N'
    if (present(trans)) trans_ = psb_toupper(trans)

    call space%init(a, c, desc, prec, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, issym=issym, &
      solver=solver, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=trans_)
    if (info /= psb_success_) return
    b = space%bsize
    blas_b = int(b,psb_mpk_)
    allocate(factor(b,b), rhs(b,b), stat=info)
    call check_allocation(desc, info)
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

    call psb_geasb(panel, desc, info, mold=space%v0, scratch=.true., n=b)
    call psb_max(desc%get_context(), info)
    if (info /= psb_success_) return
    call panel%set_asb()
    call psb_info(desc%get_context(), me, np)
    if (trace_every > 0 .and. me == psb_root_) call log_header(method)

    step = 1
    cached = 0
    do
      k = space%size
      m = k*b
      if (present(iter)) iter = step
      residual = huge(tol)
      call solve_projected(space%H(1:m,1:m), hermitian_form, factor, solution, solve_info)
      call psb_max(desc%get_context(), solve_info)
      if (solve_info == psb_success_) then
        call update_images(space, trans_, images, cached, panel, info)
        if (info /= psb_success_) return
        call lyapunov_residual(space, images, panel, solution, rhs, rhs_norm, hermitian_form, residual, info)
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
      if (space%size == k) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(residual,log_kind), 1.0_log_kind, real(tol,log_kind))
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

  module procedure psb_csylvester_blockextended
    character(*), parameter :: method = 'Block EK Sylvester'
    type(sylvester_projection) :: p
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: m, n, step, trace_every, solve_info, s
    real(psb_spk_) :: tail_a, tail_b
    integer(psb_ipk_) :: cached_a, cached_b
    type(psb_c_multivect_type), allocatable :: images_a(:), images_b(:)
    type(psb_c_multivect_type) :: panel_a, panel_b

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

    call space_a%init(a, u, desc_a, prec_a, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_a, solver=solver_a, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans='N')
    if (info /= psb_success_) return
    call space_b%init(b, v, desc_b, prec_b, info, maxdim=2*min(4_psb_ipk_,maxit), tol=basis_tol, &
      issym=issym_b, solver=solver_b, inner_tol=inner_tol, inner_maxit=inner_maxit, inner_restart=inner_restart, trans=p%op)
    if (info /= psb_success_) return
    s = space_a%bsize
    call sylvester_rhs(p, space_a%beta, space_b%beta, desc_a, info)
    if (info /= psb_success_) return
    cached_a = 0
    cached_b = 0
    call psb_geasb(panel_a, desc_a, info, mold=space_a%v0, scratch=.true., n=s)
    call psb_max(desc_a%get_context(), info)
    if (info /= psb_success_) return
    call panel_a%set_asb()
    call psb_geasb(panel_b, desc_b, info, mold=space_b%v0, scratch=.true., n=s)
    call psb_max(desc_b%get_context(), info)
    if (info /= psb_success_) return
    call panel_b%set_asb()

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
        call update_images(space_a, 'N', images_a, cached_a, panel_a, info)
        if (info /= psb_success_) return
        call residual_tail(space_a, images_a, panel_a, p%y, p%hy, tail_a, info)
        if (info /= psb_success_) return
        call update_images(space_b, p%op, images_b, cached_b, panel_b, info)
        if (info /= psb_success_) return
        call residual_tail(space_b, images_b, panel_b, p%yt, p%gyt, tail_b, info)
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
      if (space_a%size*s == m .and. space_b%size*s == n) exit
      step = step+1
    end do

    if (trace_every > 0) &
      call log_end(method, int(me,psb_ipk_), step, trace_every, real(p%residual,log_kind), 1.0_log_kind, real(tol,log_kind))
    call finish_sylvester(p, desc_a, solve_info, tol, Y, info)
  end procedure psb_csylvester_blockextended

  subroutine update_images(space, trans, images, cached, panel, info)
    type(psb_c_extended_blockkrylov_type), intent(inout) :: space
    character, intent(in) :: trans
    type(psb_c_multivect_type), allocatable, intent(inout) :: images(:)
    integer(psb_ipk_), intent(inout) :: cached
    type(psb_c_multivect_type), intent(inout) :: panel
    integer(psb_ipk_), intent(out) :: info
    type(psb_c_multivect_type), allocatable :: grown(:)
    integer(psb_ipk_) :: i, capacity

    ! Keep op(A)*V on the same backend as V. Move the wrappers' storage
    ! when the space grows so that device buffers retain a single owner.
    capacity = 0
    if (allocated(images)) capacity = size(images,kind=psb_ipk_)
    if (space%size > capacity) then
      allocate(grown(space%maxdim), stat=info)
      call check_allocation(space%desc, info)
      if (info /= psb_success_) return
      do i = 1, cached
        call move_alloc(images(i)%v, grown(i)%v)
      end do
      call move_alloc(grown, images)
    end if

    info = psb_success_
    do i = cached+1, space%size
      call psb_geasb(images(i), space%desc, info, mold=space%v0, scratch=.true., n=space%bsize)
      call psb_max(space%desc%get_context(), info)
      if (info /= psb_success_) return
      call images(i)%set_asb()
      if (trans /= 'N' .and. size(space%desc%ovrlap_elem,1) > 0) then
        ! A transposed product averages shared input rows. Protect the basis.
        call psb_geaxpby(cone, space%V(i), czero, panel, space%desc, info)
        if (info /= psb_success_) return
        call psb_spmm(cone, space%a, panel, czero, images(i), space%desc, info, trans=trans)
      else
        call psb_spmm(cone, space%a, space%V(i), czero, images(i), space%desc, info, trans=trans)
      end if
      call psb_max(space%desc%get_context(), info)
      if (info /= psb_success_) return
    end do
    cached = space%size
  end subroutine update_images

  subroutine lyapunov_residual(space, images, panel, y, rhs, rhs_norm, adjoint, norm, info)
    type(psb_c_extended_blockkrylov_type), intent(inout) :: space
    type(psb_c_multivect_type), intent(inout) :: images(:), panel
    complex(psb_spk_), contiguous, intent(in) :: y(:,:), rhs(:,:)
    real(psb_spk_), intent(in) :: rhs_norm
    logical, intent(in) :: adjoint
    real(psb_spk_), intent(out) :: norm
    integer(psb_ipk_), intent(out) :: info
    integer(psb_mpk_) :: m
    integer(psb_ipk_) :: b
    complex(psb_spk_), allocatable :: hy(:,:)
    real(psb_spk_) :: tail

    b = space%bsize
    m = size(y,1,kind=psb_mpk_)
    allocate(hy(m,m), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return
    call cgemm('N', 'N', m, m, m, cone, space%H, size(space%H,1,kind=psb_mpk_), y, m, czero, hy, m)
    call residual_tail(space, images, panel, y, hy, tail, info)
    if (info /= psb_success_) return

    if (adjoint) then
      hy = hy + transpose(conjg(hy))
    else
      hy = hy + transpose(hy)
    end if
    hy(1:b,1:b) = hy(1:b,1:b) + rhs
    norm = hypot(norm2(abs(hy)), sqrt(2.0_psb_spk_)*tail) / rhs_norm
  end subroutine lyapunov_residual

  subroutine residual_tail(space, images, panel, y, hy, tail, info)
    type(psb_c_extended_blockkrylov_type), intent(inout) :: space
    type(psb_c_multivect_type), intent(inout) :: images(:), panel
    complex(psb_spk_), contiguous, intent(in) :: y(:,:), hy(:,:)
    real(psb_spk_), intent(out) :: tail
    integer(psb_ipk_), intent(out) :: info
    integer(psb_ipk_) :: b, i, j, row, col
    complex(psb_spk_), allocatable :: coeff(:,:)
    real(psb_spk_), allocatable :: column_norms(:)

    b = space%bsize
    allocate(coeff(b,b), stat=info)
    call check_allocation(space%desc, info)
    if (info /= psb_success_) return

    ! Simoncini's residual identity uses F*Y = (op(A)*V)*Y - V*(H*Y).
    ! Inexact inverse solves can contribute to every block of F. Accumulate
    ! one block column of F*Y at a time and reduce its total norm only once.
    tail = 0.0_psb_spk_
    panels: do j = 1, size(y,2,kind=psb_ipk_)/b
      col = (j-1)*b+1
      do i = 1, space%size
        row = (i-1)*b+1
        coeff = y(row:i*b,col:j*b)
        call psb_geaxpby(images(i), coeff, panel, space%desc, info, upd_flag=(i > 1))
        if (info /= psb_success_) exit panels
        coeff = -hy(row:i*b,col:j*b)
        call psb_geaxpby(space%V(i), coeff, panel, space%desc, info, upd_flag=.true.)
        if (info /= psb_success_) exit panels
      end do
      column_norms = psb_genrm2(panel, space%desc, info, global=.false.)
      if (info /= psb_success_) exit panels
      tail = hypot(tail, norm2(column_norms))
    end do panels
    call psb_max(space%desc%get_context(), info)
    if (info /= psb_success_) return
    call psb_nrm2(space%desc%get_context(), tail)
  end subroutine residual_tail

  subroutine check_allocation(desc, info)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(inout) :: info

    if (info /= psb_success_) info = psb_err_alloc_dealloc_
    call psb_max(desc%get_context(), info)
  end subroutine check_allocation
end submodule psb_cblockextended_mex_impl
