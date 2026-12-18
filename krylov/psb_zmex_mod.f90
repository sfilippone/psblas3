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
  use psb_zkrylov_mod, only : psb_z_polynomial_krylov_type
  use psb_base_mod, only : psb_ipk_, psb_dpk_, psb_desc_type, psb_zspmat_type, psb_z_vect_type
  implicit none
  private
  public :: psb_gelyapunov, psb_zlyapunov

  interface psb_gelyapunov
    module procedure psb_zlyapunov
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
  end interface
end module psb_zmex_mod
