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
! package: psb_zkrylov_mod
!
! Implementation of different Krylov subspace types, they can be used to tackle more
! complex NLA operation than solving a linear system, for which the direct Krylov solver
! in the linsolve module remain the standard.
module psb_zkrylov_mod
  use psb_base_mod, only : psb_ipk_, psb_lpk_, psb_dpk_, zzero, zone, psb_desc_type, &
    psb_zspmat_type, psb_z_vect_type, psb_z_base_multivect_type
  implicit none
  private
  public :: psb_z_polynomial_krylov_type

  type :: psb_z_polynomial_krylov_type
    ! Columns 1:size of V span K_size(op(A),v0). H(1:size,1:size) is V^* op(A) V.
    integer(psb_ipk_) :: maxdim = 0
    integer(psb_ipk_) :: size = 0
    type(psb_desc_type), pointer :: desc => null()
    real(psb_dpk_) :: tol = epsilon(1.0_psb_dpk_)
    real(psb_dpk_) :: beta = 0.0_psb_dpk_
    type(psb_z_base_multivect_type) :: V
    type(psb_zspmat_type), pointer :: a => null()
    type(psb_z_vect_type), pointer :: v0 => null()
    complex(psb_dpk_), allocatable :: H(:,:)
    logical :: issym = .false.  ! Symmetric for real and Hermitian for complex arithmetic.
    logical :: breakdown = .false.
    character, private :: trans = 'N'
    complex(psb_dpk_), allocatable, private :: residual(:)
    real(psb_dpk_), private :: residual_norm = 0.0_psb_dpk_
  contains
    procedure, pass(space) :: init => psb_z_init_polynomial_krylov
    procedure, pass(space) :: expand_v => psb_z_expand_v_polynomial_krylov
    procedure, pass(space) :: expand_dv => psb_z_expand_dv_polynomial_krylov
    generic, public :: expand => expand_v, expand_dv
    procedure, pass(space) :: reorth => psb_z_reorth_polynomial_krylov
    procedure, pass(space) :: squeeze => psb_z_squeeze_polynomial_krylov
    procedure, pass(space) :: reallocate => psb_z_reallocate_polynomial_krylov
    procedure, pass(space) :: get_residual_norm => psb_z_polynomial_krylov_residual_norm
    procedure, pass(space) :: free => psb_z_free_polynomial_krylov
  end type psb_z_polynomial_krylov_type

  interface
    ! Call collectively with assembled inputs on the same descriptor and identical options.
    ! Borrows the matrix, vector and descriptor and normalizes the first basis vector.
    ! Pass TARGET variables or associated pointers. Keep the targets alive until free or reinitialization.
    ! Keep the matrix and descriptor unchanged while using the basis.
    ! Select op(A) with trans: 'N' (default), 'T' (transpose), or 'C' (conjugate transpose).
    ! The breakdown threshold is tol * ||op(A)*q||_2 for the current basis vector q.
    module subroutine psb_z_init_polynomial_krylov(space, a, v0, desc, info, maxdim, tol, issym, trans)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_vect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character, optional, intent(in) :: trans
    end subroutine

    ! Expansion stops successfully at breakdown, possibly adding fewer columns.
    module subroutine psb_z_expand_v_polynomial_krylov(space, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_expand_dv_polynomial_krylov(space, d, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(in) :: d
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Reorthogonalizes the active basis and recomputes its projection and residual.
    module subroutine psb_z_reorth_polynomial_krylov(space, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Releases unused capacity. Later expansion can grow the storage again.
    module subroutine psb_z_squeeze_polynomial_krylov(space, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_reallocate_polynomial_krylov(space, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_free_polynomial_krylov(space, info)
      class(psb_z_polynomial_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Norm of the part of op(A)*v_size outside the current basis.
    module function psb_z_polynomial_krylov_residual_norm(space) result(norm)
      class(psb_z_polynomial_krylov_type), intent(in) :: space
      real(psb_dpk_) :: norm
    end function
  end interface
end module psb_zkrylov_mod
