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
  use psb_base_mod, only : psb_ipk_, psb_lpk_, psb_epk_, psb_dpk_, zzero, zone, psb_desc_type, &
    psb_zspmat_type, psb_z_vect_type, psb_z_base_multivect_type, psb_z_multivect_type
  use psb_prec_mod, only : psb_zprec_type
  implicit none
  private
  public :: psb_z_polynomial_krylov_type, psb_z_polynomial_blockkrylov_type
  public :: psb_z_extended_krylov_type, psb_z_extended_blockkrylov_type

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
    complex(psb_dpk_), allocatable, private :: residual(:), product(:), comm_work(:)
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

  type :: psb_z_polynomial_blockkrylov_type
    ! V(1:size) contains the active basis blocks, each with bsize columns.
    ! H(1:size*bsize,1:size*bsize) is the projected operator in that basis.
    ! size and maxdim count blocks. v0 = V(1) * beta on the owned rows.
    integer(psb_ipk_) :: maxdim = 0
    integer(psb_ipk_) :: size = 0
    integer(psb_ipk_) :: bsize = 0
    type(psb_desc_type), pointer :: desc => null()
    real(psb_dpk_) :: tol = epsilon(1.0_psb_dpk_)
    complex(psb_dpk_), allocatable :: beta(:,:)
    type(psb_z_base_multivect_type), dimension(:), allocatable :: V
    type(psb_zspmat_type), pointer :: a => null()
    class(psb_z_base_multivect_type), pointer :: v0 => null()
    complex(psb_dpk_), allocatable :: H(:,:)
    logical :: issym = .false.  ! Symmetric for real and Hermitian for complex arithmetic.
    logical :: breakdown = .false.
    character, private :: trans = 'N'
    ! The coupling is the QR factor R during expansion and W^* W at breakdown.
    complex(psb_dpk_), allocatable, private :: next_basis(:,:), coupling(:,:)
    complex(psb_dpk_), allocatable, private :: comm_work(:), transpose_input(:,:)
    type(psb_z_multivect_type), private :: qr_buffer
    real(psb_dpk_), private :: residual_norm = 0.0_psb_dpk_
  contains
    procedure, private, pass(space) :: init_base => psb_z_init_polynomial_blockkrylov
    procedure, private, pass(space) :: init_multivect => psb_z_init_mvect_polynomial_blockkrylov
    generic, public :: init => init_base, init_multivect
    procedure, pass(space) :: expand_v => psb_z_expand_v_polynomial_blockkrylov
    procedure, pass(space) :: expand_dv => psb_z_expand_dv_polynomial_blockkrylov
    generic, public :: expand => expand_v, expand_dv
    procedure, pass(space) :: reorth => psb_z_reorth_polynomial_blockkrylov
    procedure, pass(space) :: squeeze => psb_z_squeeze_polynomial_blockkrylov
    procedure, pass(space) :: reallocate => psb_z_reallocate_polynomial_blockkrylov
    procedure, pass(space) :: get_residual_norm => psb_z_polynomial_blockkrylov_residual_norm
    procedure, pass(space) :: free => psb_z_free_polynomial_blockkrylov
  end type psb_z_polynomial_blockkrylov_type

  interface
    ! Call collectively with assembled inputs on the same descriptor and identical options.
    ! Borrows the matrix, starting multivector and descriptor. Thin QR forms the first basis block.
    ! Pass TARGET variables or associated pointers. Keep the targets alive until free or reinitialization.
    ! Keep the matrix and descriptor unchanged while using the basis.
    ! Select op(A) with trans: 'N' (default), 'T' (transpose), or 'C' (conjugate transpose).
    ! The number of starting columns fixes the block width. The starting block must have full rank.
    ! maxdim sets initial capacity in blocks. issym selects block Lanczos, with block Arnoldi as the default.
    ! tol scales the breakdown tests relative to the Frobenius norm of op(A) times the current block.
    module subroutine psb_z_init_polynomial_blockkrylov(space, a, v0, desc, info, maxdim, tol, issym, trans)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_base_multivect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character, optional, intent(in) :: trans
    end subroutine

    ! With a multivector wrapper, keep its underlying storage alive as well.
    module subroutine psb_z_init_mvect_polynomial_blockkrylov(space, a, v0, desc, info, maxdim, tol, issym, trans)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_multivect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character, optional, intent(in) :: trans
    end subroutine

    ! Expansion adds complete blocks and stops successfully at breakdown.
    ! A rank-deficient residual block ends expansion at the current width.
    module subroutine psb_z_expand_v_polynomial_blockkrylov(space, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_expand_dv_polynomial_blockkrylov(space, d, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(in) :: d
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Reorthogonalizes the active basis and recomputes its projection and residual.
    module subroutine psb_z_reorth_polynomial_blockkrylov(space, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Releases unused capacity. Later expansion can grow the storage again.
    module subroutine psb_z_squeeze_polynomial_blockkrylov(space, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_reallocate_polynomial_blockkrylov(space, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine psb_z_free_polynomial_blockkrylov(space, info)
      class(psb_z_polynomial_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Frobenius norm of the last residual block, before QR.
    ! When weights is present, return the norm after multiplying that block by
    ! weights, with bsize rows. Call collectively with the same weights.
    module function psb_z_polynomial_blockkrylov_residual_norm(space, weights) result(norm)
      class(psb_z_polynomial_blockkrylov_type), intent(in) :: space
      complex(psb_dpk_), optional, intent(in) :: weights(:,:)
      real(psb_dpk_) :: norm
    end function
  end interface

  type :: psb_z_extended_krylov_type
    ! Columns 1:size of V hold the ordered basis pairs for the positive and inverse powers of op(A).
    ! H(1:size,1:size) is V^* op(A) V, and v0 = beta * V%v(:,1).
    ! size and maxdim count columns. Each complete expansion step adds one pair.
    integer(psb_ipk_) :: size = 0
    integer(psb_ipk_) :: maxdim = 0
    real(psb_dpk_) :: beta = 0.0_psb_dpk_
    real(psb_dpk_) :: tol = epsilon(1.0_psb_dpk_)
    type(psb_z_base_multivect_type) :: V
    complex(psb_dpk_), allocatable :: H(:,:)
    type(psb_desc_type), pointer :: desc => null()
    type(psb_zspmat_type), pointer :: a => null()
    type(psb_z_vect_type), pointer :: v0 => null()
    logical :: issym = .false.  ! Symmetric for real and Hermitian for complex arithmetic.
    logical :: breakdown = .false.
    character, private :: trans = 'N'

    ! These controls may be changed collectively before retrying an inverse solve.
    real(psb_dpk_) :: inner_tol = sqrt(epsilon(1.0_psb_dpk_))
    integer(psb_ipk_) :: inner_maxit = 1000
    integer(psb_ipk_) :: inner_restart = 10
    class(psb_zprec_type), pointer, private :: prec => null()
    character(:), allocatable, private :: solver
    complex(psb_dpk_), allocatable, private :: comm_work(:), product_input(:,:)
    type(psb_z_vect_type), private :: inner_rhs, inner_solution
    integer(psb_ipk_), private :: inner_iter = 0
    real(psb_dpk_), private :: inner_err = huge(1.0_psb_dpk_)
  contains
    procedure, pass(space) :: init => psb_z_init_extended_krylov
    procedure, pass(space) :: expand_v => psb_z_expand_v_extended_krylov
    procedure, pass(space) :: expand_dv => psb_z_expand_dv_extended_krylov
    generic, public :: expand => expand_v, expand_dv
    procedure, pass(space) :: reorth => psb_z_reorth_extended_krylov
    procedure, pass(space) :: squeeze => psb_z_squeeze_extended_krylov
    procedure, pass(space) :: reallocate => psb_z_reallocate_extended_krylov
    procedure, pass(space) :: get_inner_info => psb_z_extended_krylov_inner_info
    procedure, pass(space) :: free => psb_z_free_extended_krylov
  end type psb_z_extended_krylov_type

  interface
    ! Call collectively with the same options. Pass assembled TARGET variables or
    ! associated pointers and keep the borrowed targets alive until free or reinitialization.
    ! Select op(A) with trans: 'N' (default), 'T' (transpose), or 'C' (conjugate transpose).
    ! The initial pair is formed from v0 and op(A)^{-1} v0, retaining v0 alone if they are dependent.
    ! maxdim is the initial column capacity. tol is the relative basis breakdown tolerance.
    !
    ! Build the preconditioner for A. The inner solver applies trans to both.
    ! Choose a solver compatible with op(A) and its preconditioner. GMRES is the default.
    ! CG-family methods require a positive definite operator and a compatible preconditioner.
    ! For a symmetry-dependent solver with trans other than 'N', set issym and use a mode
    ! that leaves the operator invariant under the stated symmetry.
    ! inner_tol applies to the true relative residual. inner_restart supplies the solver's restart parameter.
    ! Optional gram contains F^* F, F = op(A) V - V H. Pass it to each subsequent
    ! expansion of this basis. Reorthogonalization invalidates this matrix.
    ! If the first inverse solve fails, expand can retry it with the normalized v0 already in the basis.
    module subroutine psb_z_init_extended_krylov(space, a, v0, desc, prec, info, &
        maxdim, tol, issym, solver, inner_tol, inner_maxit, inner_restart, trans, gram)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_vect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      class(psb_zprec_type), pointer, intent(in) :: prec
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character(*), optional, intent(in) :: solver
      real(psb_dpk_), optional, intent(in) :: inner_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
      character, optional, intent(in) :: trans
      complex(psb_dpk_), allocatable, optional, intent(out) :: gram(:,:)
    end subroutine

    ! Try one pair. Rank loss stops expansion successfully and sets breakdown.
    ! An unsuccessful inverse solve returns nonzero info and retains the last valid basis and projection.
    module subroutine psb_z_expand_v_extended_krylov(space, info, gram)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
      complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    end subroutine

    ! Try up to d pairs, with the same stopping conditions as single-pair expansion.
    module subroutine psb_z_expand_dv_extended_krylov(space, d, info, gram)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(in) :: d
      integer(psb_ipk_), intent(out) :: info
      complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    end subroutine

    ! Reorthogonalize in column order and recompute H.
    module subroutine psb_z_reorth_extended_krylov(space, info)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Release unused column capacity.
    module subroutine psb_z_squeeze_extended_krylov(space, info)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Grow storage for further pairs.
    module subroutine psb_z_reallocate_extended_krylov(space, info)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Iteration count and measured true relative residual of the last inverse solve.
    module subroutine psb_z_extended_krylov_inner_info(space, iter, err)
      class(psb_z_extended_krylov_type), intent(in) :: space
      integer(psb_ipk_), intent(out) :: iter
      real(psb_dpk_), intent(out) :: err
    end subroutine

    ! Release owned storage and detach borrowed targets.
    module subroutine psb_z_free_extended_krylov(space, info)
      class(psb_z_extended_krylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine
  end interface

  type :: psb_z_extended_blockkrylov_type
    ! size and maxdim count blocks of bsize columns. v0 = V(1) * beta.
    ! V(2*j-1), V(2*j) are the forward and inverse blocks of pair j.
    ! For k = size*bsize, H(1:k,1:k) is V^* op(A) V.
    integer(psb_ipk_) :: bsize = 0
    integer(psb_ipk_) :: size = 0
    integer(psb_ipk_) :: maxdim = 0
    complex(psb_dpk_), allocatable :: beta(:,:)
    real(psb_dpk_) :: tol = epsilon(1.0_psb_dpk_)
    type(psb_z_multivect_type), allocatable :: V(:)
    complex(psb_dpk_), allocatable :: H(:,:)
    type(psb_desc_type), pointer :: desc => null()
    type(psb_zspmat_type), pointer :: a => null()
    class(psb_z_base_multivect_type), pointer :: v0 => null()
    logical :: issym = .false.  ! Symmetric for real and Hermitian for complex arithmetic.
    logical :: breakdown = .false.
    character, private :: trans = 'N'

    ! These controls may be changed collectively before retrying an inverse solve.
    real(psb_dpk_) :: inner_tol = sqrt(epsilon(1.0_psb_dpk_))
    integer(psb_ipk_) :: inner_maxit = 1000
    integer(psb_ipk_) :: inner_restart = 10
    class(psb_zprec_type), pointer, private :: prec => null()
    character(:), allocatable, private :: solver
    complex(psb_dpk_), allocatable, private :: comm_work(:)
    type(psb_z_multivect_type), private :: inner_rhs, inner_solution
    integer(psb_ipk_), private :: inner_iter = 0
    real(psb_dpk_), private :: inner_err = huge(1.0_psb_dpk_)
  contains
    procedure, private, pass(space) :: init_base => psb_z_init_extended_blockkrylov
    procedure, private, pass(space) :: init_multivect => psb_z_init_mvect_extended_blockkrylov
    generic, public :: init => init_base, init_multivect
    procedure, pass(space) :: expand_v => psb_z_expand_v_extended_blockkrylov
    procedure, pass(space) :: expand_dv => psb_z_expand_dv_extended_blockkrylov
    generic, public :: expand => expand_v, expand_dv
    procedure, pass(space) :: reorth => psb_z_reorth_extended_blockkrylov
    procedure, pass(space) :: squeeze => psb_z_squeeze_extended_blockkrylov
    procedure, pass(space) :: reallocate => psb_z_reallocate_extended_blockkrylov
    procedure, pass(space) :: get_inner_info => psb_z_extended_blockkrylov_inner_info
    procedure, pass(space) :: free => psb_z_free_extended_blockkrylov
  end type psb_z_extended_blockkrylov_type

  interface
    ! Call collectively with the same options. Pass assembled TARGET variables or
    ! associated pointers and keep the borrowed targets alive until free or reinitialization.
    ! Select op(A) with trans: 'N' (default), 'T' (transpose), or 'C' (conjugate transpose).
    ! The full-rank starting block sets bsize. Thin QR produces V(1) and beta.
    ! The first inverse image completes the initial pair if it adds bsize independent columns.
    ! maxdim is the initial block capacity. tol sets the relative breakdown tolerance,
    ! with a numerical rank threshold of k times machine epsilon for k candidate and basis columns.
    !
    ! Build the preconditioner for A. The inner solver applies trans to both.
    ! Choose a solver compatible with op(A) and its preconditioner. GMRES (alias RGMRES) is the default.
    ! CG and DP-BCG require a positive definite operator and a compatible preconditioner.
    ! For a symmetry-dependent solver with trans other than 'N', set issym and use a mode
    ! that leaves the operator invariant under the stated symmetry.
    ! inner_tol bounds every true relative column residual. inner_restart sets the GMRES restart length.
    ! Optional gram contains F^* F, F = op(A) V - V H. Pass it to each subsequent
    ! expansion of this basis. Reorthogonalization invalidates this matrix.
    ! If the first inverse solve fails, expand can retry it with the normalized v0 already in the basis.
    module subroutine psb_z_init_extended_blockkrylov(space, a, v0, desc, prec, info, &
        maxdim, tol, issym, solver, inner_tol, inner_maxit, inner_restart, trans, gram)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_base_multivect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      class(psb_zprec_type), pointer, intent(in) :: prec
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character(*), optional, intent(in) :: solver
      real(psb_dpk_), optional, intent(in) :: inner_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
      character, optional, intent(in) :: trans
      complex(psb_dpk_), allocatable, optional, intent(out) :: gram(:,:)
    end subroutine

    ! Keep the underlying storage of a wrapped starting block alive as well.
    module subroutine psb_z_init_mvect_extended_blockkrylov(space, a, v0, desc, prec, info, &
        maxdim, tol, issym, solver, inner_tol, inner_maxit, inner_restart, trans, gram)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      type(psb_zspmat_type), pointer, intent(in) :: a
      type(psb_z_multivect_type), pointer, intent(in) :: v0
      type(psb_desc_type), pointer, intent(in) :: desc
      class(psb_zprec_type), pointer, intent(in) :: prec
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: maxdim
      real(psb_dpk_), optional, intent(in) :: tol
      logical, optional, intent(in) :: issym
      character(*), optional, intent(in) :: solver
      real(psb_dpk_), optional, intent(in) :: inner_tol
      integer(psb_ipk_), optional, intent(in) :: inner_maxit, inner_restart
      character, optional, intent(in) :: trans
      complex(psb_dpk_), allocatable, optional, intent(out) :: gram(:,:)
    end subroutine

    ! Try one pair. Rank loss stops expansion successfully and sets breakdown.
    ! An unsuccessful inverse solve returns nonzero info and retains the last valid basis and projection.
    module subroutine psb_z_expand_v_extended_blockkrylov(space, info, gram)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
      complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    end subroutine

    ! Try up to d pairs, with the same stopping conditions as single-pair expansion.
    module subroutine psb_z_expand_dv_extended_blockkrylov(space, d, info, gram)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(in) :: d
      integer(psb_ipk_), intent(out) :: info
      complex(psb_dpk_), allocatable, optional, intent(inout) :: gram(:,:)
    end subroutine

    ! Reorthogonalize in block order and recompute H.
    module subroutine psb_z_reorth_extended_blockkrylov(space, info)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Release unused block capacity.
    module subroutine psb_z_squeeze_extended_blockkrylov(space, info)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Grow storage for further pairs.
    module subroutine psb_z_reallocate_extended_blockkrylov(space, info)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    ! Iteration count and maximum true relative column residual of the last inverse solve.
    module subroutine psb_z_extended_blockkrylov_inner_info(space, iter, err)
      class(psb_z_extended_blockkrylov_type), intent(in) :: space
      integer(psb_ipk_), intent(out) :: iter
      real(psb_dpk_), intent(out) :: err
    end subroutine

    ! Release owned storage and detach borrowed targets.
    module subroutine psb_z_free_extended_blockkrylov(space, info)
      class(psb_z_extended_blockkrylov_type), intent(inout) :: space
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine allocate_comm_work(desc, width, min_size, work, info)
      type(psb_desc_type), intent(inout), target :: desc
      integer(psb_ipk_), intent(in) :: width
      integer(psb_epk_), intent(in) :: min_size
      complex(psb_dpk_), allocatable, intent(out) :: work(:)
      integer(psb_ipk_), intent(out) :: info
    end subroutine

    module subroutine grow_residual_gram(h, m, b, desc, gram, info)
      complex(psb_dpk_), intent(in) :: h(:,:)
      integer(psb_ipk_), intent(in) :: m, b
      type(psb_desc_type), intent(in) :: desc
      complex(psb_dpk_), allocatable, intent(inout) :: gram(:,:)
      integer(psb_ipk_), intent(out) :: info
    end subroutine
  end interface
end module psb_zkrylov_mod
