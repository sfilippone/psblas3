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
! package: psb_zmex_mod
!
! This module contains the implementation of some linear matrix equation solvers
! based on Krylov subspace methods. The subspace creation, and expansion is
! implemented in the module psb_zkrylov_mod, which is used here. For using
! a Krylov method in this contex, it is required that the right-hand side of
! of the matrix equation is low-rank.
!
module psb_zmex_mod
  use psb_zkrylov_mod, only : psb_z_polynomial_krylov_type, psb_z_polynomial_blockkrylov_type, &
    psb_z_extended_krylov_type, psb_z_extended_blockkrylov_type
  use psb_base_mod, only : psb_ipk_, psb_cmp_ctxt, psb_dpk_, psb_desc_type, psb_zspmat_type, &
    psb_z_vect_type, psb_z_multivect_type, zone
  use psb_prec_mod, only : psb_zprec_type
  implicit none
  private
  public :: psb_gelyapunov, psb_zlyapunov, psb_zlyapunov_block
  public :: psb_zlyapunov_extended, psb_zlyapunov_blockextended
  public :: psb_gesylvester, psb_zsylvester, psb_zsylvester_block
  public :: psb_zsylvester_extended, psb_zsylvester_blockextended
  integer(psb_ipk_), parameter :: singular_projection = 1

  ! Replicated quantities for the two-sided Galerkin projection.
  type :: sylvester_projection
    character :: op = 'T'
    complex(psb_dpk_), allocatable :: rhs(:,:), y(:,:), yt(:,:)
    real(psb_dpk_) :: scale_a, scale_b, rhs_norm, residual
  end type sylvester_projection

  interface psb_gesylvester
    module procedure psb_zsylvester, psb_zsylvester_block
    module procedure psb_zsylvester_extended, psb_zsylvester_blockextended
  end interface

  interface psb_gelyapunov
    module procedure psb_zlyapunov, psb_zlyapunov_block
    module procedure psb_zlyapunov_extended, psb_zlyapunov_blockextended
  end interface

  interface
    ! Solve A*X + X*A^T = -c*c^T with X approximated by V*Y*V^T.
    ! With adjoint=.true., replace all transposes by conjugate transposes.
    ! Pass assembled targets (or associated pointers) as for space%init.
    ! maxit limits the basis dimension. issym selects Lanczos for real symmetric
    ! or complex Hermitian A. Arnoldi is the default.
    ! tol and err refer to the estimated Frobenius residual relative to ||c||_2**2.
    ! iter reports the final basis dimension. trace logs every trace steps.
    ! info=0 indicates convergence. info=-1 returns the current approximation
    ! after reaching maxit or Krylov breakdown without meeting tol.
    ! Y is allocated for the returned basis dimension when a solution is available.
    module subroutine psb_zlyapunov(space, a, desc, c, Y, maxit, tol, trace, issym, info, iter, err, adjoint)
      type(psb_z_polynomial_krylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_desc_type), pointer, intent(in) :: desc
      type(psb_z_vect_type), pointer, intent(in) :: c
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
    end subroutine psb_zlyapunov

    ! Solve A*X + X*A^T = -C*C^T with X approximated by V*Y*V^T.
    ! With adjoint=.true., replace all transposes by conjugate transposes.
    ! C is an assembled multivector with linearly independent columns.
    ! Keep the assembled matrix, descriptor and multivector targets alive while using space.
    ! maxit, iter and trace count blocks. Y has size iter*space%bsize in each dimension.
    ! issym selects block Lanczos for symmetric/Hermitian A. Block Arnoldi is the default.
    ! tol and err are relative to the Frobenius norm of the full right-hand side.
    ! info=0 indicates convergence. info=-1 returns the current approximation if
    ! maxit or fixed-width Krylov breakdown stops expansion before convergence.
    module subroutine psb_zlyapunov_block(space, a, desc, c, Y, maxit, tol, trace, issym, info, iter, err, adjoint)
      type(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_desc_type), pointer, intent(in) :: desc
      type(psb_z_multivect_type), pointer, intent(in) :: c
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
    end subroutine psb_zlyapunov_block

    ! Solve op(A)*X + X*op(A)^T = -c*c^T by extended Krylov projection, with
    ! X = V*Y*V^T as the returned approximation. trans selects op(A): 'N'
    ! (default), 'T' (transpose), or 'C' (conjugate transpose).
    ! adjoint=.true. uses conjugate transposes on the right in the equation
    ! and in the approximation.
    ! Call collectively. The matrix, descriptor, RHS and preconditioner are borrowed
    ! as in space%init, which also defines the optional inner-solve arguments.
    ! Build prec for A and select an inner solver compatible with op(A).
    ! maxit, iter and trace count pair steps, starting at one for the initial pair.
    ! Y is square with space%size rows, including a one-column space at initial breakdown.
    ! tol and err are relative Frobenius residuals, scaled by ||c||_2**2.
    ! basis_tol controls basis breakdown independently of tol and inner_tol.
    ! info=0 indicates convergence. info=-1 returns the current approximation if
    ! the step limit or basis breakdown stops expansion before convergence.
    module subroutine psb_zlyapunov_extended(space, a, desc, c, prec, Y, maxit, tol, trace, issym, &
        info, iter, err, adjoint, solver, inner_tol, inner_maxit, inner_restart, basis_tol, trans)
      type(psb_z_extended_krylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_desc_type), pointer, intent(in) :: desc
      type(psb_z_vect_type), pointer, intent(in) :: c
      class(psb_zprec_type), pointer, intent(in) :: prec
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
      character(*), optional, intent(in) :: solver
      real(psb_dpk_), optional, intent(in) :: inner_tol, basis_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
      character, optional, intent(in) :: trans
    end subroutine psb_zlyapunov_extended

    ! Solve op(A)*X + X*op(A)^T = -C*C^T by extended block Krylov projection.
    ! X = V*Y*V^T. With adjoint=.true., use conjugate transposes on the right.
    ! trans selects op(A) independently as 'N' (default), 'T' or 'C'.
    ! C is an assembled multivector with linearly independent columns.
    ! Call collectively and keep A, desc, C and prec alive as for space%init.
    ! Build prec for A. The inner solver and basis_tol options pass through to space%init.
    ! maxit, iter and trace count block pairs, starting at one for the initial step.
    ! Y has order space%size*space%bsize, including a single block at initial breakdown.
    ! tol and err refer to the Frobenius residual relative to the full right-hand side.
    ! info=0 indicates convergence. info=-1 returns the current approximation if
    ! the step limit or basis breakdown stops expansion before convergence.
    module subroutine psb_zlyapunov_blockextended(space, a, desc, c, prec, Y, maxit, tol, trace, issym, &
        info, iter, err, adjoint, solver, inner_tol, inner_maxit, inner_restart, basis_tol, trans)
      type(psb_z_extended_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_desc_type), pointer, intent(in) :: desc
      type(psb_z_multivect_type), pointer, intent(in) :: c
      class(psb_zprec_type), pointer, intent(in) :: prec
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
      character(*), optional, intent(in) :: solver
      real(psb_dpk_), optional, intent(in) :: inner_tol, basis_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
      character, optional, intent(in) :: trans
    end subroutine psb_zlyapunov_blockextended

    ! Solve A*X + X*B = -U*V^T. Return X approximately as P*Y*Q^T,
    ! with bases P for (A,U) and Q for (B^T,V). With adjoint=.true.,
    ! use B^H, V^H and Q^H in place of the three transposes. X*B is unchanged.
    ! The two square matrices can have different orders and distributions.
    ! Call collectively on the same context and keep all borrowed targets alive.
    ! U and V are vectors or full-rank multivectors of the same column count.
    ! issym_a and issym_b independently flag symmetric/Hermitian operators.
    ! maxit, iter and trace count simultaneous steps (pairs for extended spaces).
    ! One space can stop growing before the other, so Y may be rectangular.
    ! tol and err refer to the Frobenius residual relative to the RHS norm.
    ! info=0 indicates convergence. info=-1 returns the last approximation if
    ! maxit is reached or neither space can grow before reaching tol.
    module subroutine psb_zsylvester(space_a, space_b, a, desc_a, u, b, desc_b, v, &
        Y, maxit, tol, trace, issym_a, issym_b, info, iter, err, adjoint)
      type(psb_z_polynomial_krylov_type), intent(inout) :: space_a, space_b
      type(psb_zspmat_type), pointer, intent(in) :: a, b
      type(psb_desc_type), pointer, intent(in) :: desc_a, desc_b
      type(psb_z_vect_type), pointer, intent(in) :: u, v
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym_a, issym_b
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
    end subroutine psb_zsylvester

    module subroutine psb_zsylvester_block(space_a, space_b, a, desc_a, u, b, desc_b, v, &
        Y, maxit, tol, trace, issym_a, issym_b, info, iter, err, adjoint)
      type(psb_z_polynomial_blockkrylov_type), intent(inout) :: space_a, space_b
      type(psb_zspmat_type), pointer, intent(in) :: a, b
      type(psb_desc_type), pointer, intent(in) :: desc_a, desc_b
      type(psb_z_multivect_type), pointer, intent(in) :: u, v
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym_a, issym_b
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
    end subroutine psb_zsylvester_block

    ! Extended variants borrow preconditioners built for A and B. The right
    ! inner solver and preconditioner act with the same transpose as the basis.
    ! Select the two solvers independently. Shared inner tolerances and limits
    ! and the breakdown tolerance are passed to both space%init calls.
    module subroutine psb_zsylvester_extended(space_a, space_b, a, desc_a, u, b, desc_b, v, &
        prec_a, prec_b, Y, maxit, tol, trace, issym_a, issym_b, info, iter, err, adjoint, &
        solver_a, solver_b, inner_tol, inner_maxit, inner_restart, basis_tol)
      type(psb_z_extended_krylov_type), intent(inout) :: space_a, space_b
      type(psb_zspmat_type), pointer, intent(in) :: a, b
      type(psb_desc_type), pointer, intent(in) :: desc_a, desc_b
      type(psb_z_vect_type), pointer, intent(in) :: u, v
      class(psb_zprec_type), pointer, intent(in) :: prec_a, prec_b
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym_a, issym_b
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
      character(*), optional, intent(in) :: solver_a, solver_b
      real(psb_dpk_), optional, intent(in) :: inner_tol, basis_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
    end subroutine psb_zsylvester_extended

    module subroutine psb_zsylvester_blockextended(space_a, space_b, a, desc_a, u, b, desc_b, v, &
        prec_a, prec_b, Y, maxit, tol, trace, issym_a, issym_b, info, iter, err, adjoint, &
        solver_a, solver_b, inner_tol, inner_maxit, inner_restart, basis_tol)
      type(psb_z_extended_blockkrylov_type), intent(inout) :: space_a, space_b
      type(psb_zspmat_type), pointer, intent(in) :: a, b
      type(psb_desc_type), pointer, intent(in) :: desc_a, desc_b
      type(psb_z_multivect_type), pointer, intent(in) :: u, v
      class(psb_zprec_type), pointer, intent(in) :: prec_a, prec_b
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(in) :: maxit
      real(psb_dpk_), intent(in) :: tol
      integer(psb_ipk_), optional, intent(in) :: trace
      logical, optional, intent(in) :: issym_a, issym_b
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_dpk_), optional, intent(out) :: err
      logical, optional, intent(in) :: adjoint
      character(*), optional, intent(in) :: solver_a, solver_b
      real(psb_dpk_), optional, intent(in) :: inner_tol, basis_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
    end subroutine psb_zsylvester_blockextended

    module subroutine sylvester_rhs(p, beta_a, beta_b, desc, info)
      type(sylvester_projection), intent(inout) :: p
      complex(psb_dpk_), intent(in) :: beta_a(:,:), beta_b(:,:)
      type(psb_desc_type), intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
    end subroutine sylvester_rhs

    module subroutine project_sylvester(p, h, dim_a, g, dim_b, info)
      type(sylvester_projection), intent(inout) :: p
      complex(psb_dpk_), contiguous, intent(in) :: h(:,:), g(:,:)
      integer(psb_ipk_), intent(in) :: dim_a, dim_b
      integer(psb_ipk_), intent(out) :: info
    end subroutine project_sylvester

    module subroutine finish_sylvester(p, desc, solve_info, tol, Y, info)
      type(sylvester_projection), intent(inout) :: p
      type(psb_desc_type), intent(in) :: desc
      integer(psb_ipk_), intent(in) :: solve_info
      real(psb_dpk_), intent(in) :: tol
      complex(psb_dpk_), allocatable, intent(out) :: Y(:,:)
      integer(psb_ipk_), intent(out) :: info
    end subroutine finish_sylvester

    ! With F = op(A) V - V H, the squared border norm is trace(Y^* (F^* F) Y).
    module function residual_tail(gram, y) result(tail)
      complex(psb_dpk_), contiguous, intent(in) :: gram(:,:), y(:,:)
      real(psb_dpk_) :: tail
    end function residual_tail

    module function lyapunov_residual(h, y, rhs, rhs_norm, tail, adjoint) result(residual)
      complex(psb_dpk_), contiguous, intent(in) :: h(:,:), y(:,:), rhs(:,:)
      real(psb_dpk_), intent(in) :: rhs_norm, tail
      logical, intent(in) :: adjoint
      real(psb_dpk_) :: residual
    end function lyapunov_residual

    ! rhs_factor occupies the leading rows of the projected right-hand side factor.
    module subroutine solve_projected(h, adjoint, rhs_factor, solution, info)
      complex(psb_dpk_), intent(in) :: h(:,:), rhs_factor(:,:)
      logical, intent(in) :: adjoint
      complex(psb_dpk_), allocatable, intent(out) :: solution(:,:)
      integer(psb_ipk_), intent(out) :: info
    end subroutine solve_projected
  end interface
end module psb_zmex_mod
