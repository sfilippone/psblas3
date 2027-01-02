!
!                Parallel Sparse BLAS  version 3.5
!      (C) Copyright 2006-2018
!        Salvatore Filippone
!        Alfredo Buttari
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
module psb_d_psblas_mod
  use psb_desc_mod, only : psb_desc_type, psb_dpk_, psb_ipk_, psb_lpk_
  use psb_d_vect_mod, only : psb_d_vect_type
  use psb_d_multivect_mod, only : psb_d_multivect_type
  use psb_d_mat_mod, only : psb_dspmat_type

  interface psb_geqr
    ! Thin Householder QR. On success x stores Q and the leading square block
    ! of r stores the replicated R. The caller provides storage for r.
    ! By default a numerically rank-deficient input returns psb_err_invalid_mvect_state_.
    ! With complete=.true. Q retains all n orthonormal columns even if R is singular.
    subroutine psb_dgeqr(x, r, desc, info, complete)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x
      real(psb_dpk_), intent(inout) :: r(:,:)
      type(psb_desc_type), intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      logical, optional, intent(in) :: complete
    end subroutine

    ! Reuse caller-provided host workspace for the halo update.
    subroutine psb_dgeqr_work(x, r, desc, info, work, complete)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x
      real(psb_dpk_), intent(inout) :: r(:,:), work(:)
      type(psb_desc_type), intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      logical, optional, intent(in) :: complete
    end subroutine
  end interface

  interface psb_gecholeskyqr
    ! k passes (default 2). A shift applies to the first Gram matrix only.
    ! With k=3 and no explicit s, use the shiftedCholeskyQR3 shift.
    subroutine psb_d_choleskyqr(x, r, desc, info, k, s)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x
      real(psb_dpk_), intent(inout) :: r(:,:)
      type(psb_desc_type), intent(in) :: desc
      integer(psb_ipk_), intent(out) :: info
      integer(psb_ipk_), optional, intent(in) :: k
      real(psb_dpk_), optional, intent(in) :: s
    end subroutine
  end interface

  interface psb_gedot
    function psb_ddot_vect(x, y, desc_a,info, global) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_vect_type), intent(inout) :: x, y
      type(psb_desc_type), intent(in)      :: desc_a
      integer(psb_ipk_), intent(out)       :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_ddot_vect

    function psb_ddotv(x, y, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:), y(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: psb_ddotv
    end function psb_ddotv

    function psb_ddot(x, y, desc_a, info, jx, jy, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:, :), y(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: jx, jy
      logical, intent(in), optional           :: global
      real(psb_dpk_)  :: psb_ddot
    end function psb_ddot
  end interface

  interface psb_gedots
    subroutine psb_ddotvs(res, x, y, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res
      real(psb_dpk_), intent(in)      :: x(:), y(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional   :: global
    end subroutine psb_ddotvs

    subroutine psb_dmdots(res, x, y, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res(:)
      real(psb_dpk_), intent(in)      :: x(:, :), y(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional   :: global
    end subroutine psb_dmdots

    ! Compute the distributed Gram product X^H Y for array multivectors.
    ! Res has size(x,2) rows and size(y,2) columns.
    subroutine psb_ddot_mvect_array(res, x, y, desc)
      import :: psb_desc_type, psb_dpk_
      real(psb_dpk_), contiguous, intent(out) :: res(:,:)
      real(psb_dpk_), contiguous, intent(in) :: x(:,:), y(:,:)
      type(psb_desc_type), intent(in) :: desc
    end subroutine psb_ddot_mvect_array

    ! mvect dot products now available only as subroutines. 
    ! Maybe worth to implemented them also as allocatable-output functions
    subroutine psb_ddot_mvect(x, y, xty, desc_a, info, global)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x, y
      real(psb_dpk_), intent(out)               :: xty(:, :)
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional             :: global
    end subroutine psb_ddot_mvect

    subroutine psb_ddot_mvect_vect(x, y, xty, desc_a, info, global)
      import :: psb_d_multivect_type, psb_d_vect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x
      type(psb_d_vect_type), intent(inout)      :: y
      real(psb_dpk_), intent(out)               :: xty(:)
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional             :: global
    end subroutine psb_ddot_mvect_vect
  end interface

  interface psb_geaxpby
    subroutine psb_daxpby_vect(alpha, x, beta, y, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_daxpby_vect

    subroutine psb_daxpby_extract_c(alpha, x, idx_x, beta, y, desc_a, info)
      import :: psb_d_multivect_type, psb_d_vect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_d_multivect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)             :: idx_x
      type(psb_d_vect_type), intent(inout)      :: y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_extract_c

    subroutine psb_daxpby_mv_v_full(alpha, x, beta, y, desc_a, info)
      import :: psb_d_multivect_type, psb_d_vect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_d_vect_type), intent(inout)      :: x
      type(psb_d_multivect_type), intent(inout) :: y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_v_full

    subroutine psb_daxpby_mv_v_idxs(alpha, x, beta, y, idx_y, desc_a, info)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_d_vect_type), intent(inout)      :: x
      type(psb_d_multivect_type), intent(inout) :: y
      integer(psb_ipk_), intent(in)             :: idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_v_idxs

    subroutine psb_daxpby_mv_m_full(alpha, x, beta, y, desc_a, info)
      import :: psb_d_multivect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_d_multivect_type), intent(inout) :: x, y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_m_full

    subroutine psb_daxpby_mv_m_full_out(alpha, x, beta, y, z, desc_a, info)
      import :: psb_d_multivect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x, y, z
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_m_full_out

    subroutine psb_daxpby_mv_m_idxs(alpha, x, idx_x, beta, y, idx_y, desc_a, info)
      import :: psb_d_multivect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_d_multivect_type), intent(inout) :: x, y
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_m_idxs

    subroutine psb_daxpby_mv_vv(alpha, x, beta, y, gamma, z, idx_z, desc_a, info)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, &
              & psb_d_vect_type, psb_d_multivect_type
      real(psb_dpk_), intent(in)                :: alpha, beta, gamma
      type(psb_d_vect_type), intent(inout)      :: x, y
      type(psb_d_multivect_type), intent(inout) :: z
      integer(psb_ipk_), intent(in)             :: idx_z
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_vv

    subroutine psb_daxpby_mv_mv(alpha, x, beta, y, idx_y, gamma, z, idx_z, desc_a, info)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta, gamma
      type(psb_d_vect_type), intent(inout)      :: x
      type(psb_d_multivect_type), intent(inout) :: y, z
      integer(psb_ipk_), intent(in)             :: idx_y, idx_z
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_mv

    subroutine psb_daxpby_mv_mm_idxs(alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, desc_a, info)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, &
              & psb_d_multivect_type
      real(psb_dpk_), intent(in)                :: alpha, beta, gamma
      type(psb_d_multivect_type), intent(inout) :: x, y, z
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y, idx_z
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_mm_idxs

    subroutine psb_daxpby_mv_mm_full(alpha, x, beta, y, gamma, z, desc_a, info)
      import :: psb_d_multivect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta, gamma
      type(psb_d_multivect_type), intent(inout) :: x, y, z
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_mm_full

    subroutine psb_daxpby_mv_mm_out(alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, w, idx_w, desc_a, info)
      import :: psb_d_multivect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta, gamma
      type(psb_d_multivect_type), intent(inout) :: x, y, z, w
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y, idx_z, idx_w
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
    end subroutine psb_daxpby_mv_mm_out

    subroutine psb_daxpby_mv_cspan1D(x, coeff, y, desc_a, info, upd_flag)
      import :: psb_d_multivect_type, psb_d_vect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_multivect_type), intent(inout) :: x
      real(psb_dpk_), intent(in)                :: coeff(:)
      type(psb_d_vect_type), intent(inout)      :: y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional             :: upd_flag
    end subroutine psb_daxpby_mv_cspan1D

    subroutine psb_daxpby_mv_cspan2D(x, coeff, y, desc_a, info, upd_flag)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, &
              & psb_d_multivect_type
      type(psb_d_multivect_type), intent(inout) :: x, y
      real(psb_dpk_), intent(in)                :: coeff(:, :)
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional             :: upd_flag
    end subroutine psb_daxpby_mv_cspan2D

    subroutine psb_daxpby_vect_out(alpha, x, beta, y, z, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_d_vect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_daxpby_vect_out
    
    subroutine psb_daxpbyv(alpha, x, beta, y, desc_a, info)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_daxpbyv
    
    subroutine psb_daxpbyvout(alpha, x, beta, y, z, desc_a, info)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:), y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_daxpbyvout
    
    subroutine psb_daxpby(alpha, x, beta, y, desc_a, info, n, jx, jy)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(inout)   :: y(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: n, jx, jy
    end subroutine psb_daxpby
  end interface

  interface psb_upd_xyz
    subroutine psb_d_upd_xyz_vect(alpha, beta, gamma, delta, x, y, z, &
                                & desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta, gamma, delta
      type(psb_d_vect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_d_upd_xyz_vect
  end interface psb_upd_xyz
  
  interface psb_geamax
    function psb_damax(x, desc_a, info, jx, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: jx
      logical, intent(in), optional           :: global
      real(psb_dpk_)  :: psb_damax
    end function psb_damax

    function psb_damaxv(x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: psb_damaxv
    end function psb_damaxv

    function psb_damax_vect(x, desc_a, info, global) result(res)
      import :: psb_desc_type, psb_d_vect_type, psb_dpk_, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_damax_vect
  end interface

#if !defined(PSB_HAVE_BUGGY_GENERICS)
  interface psb_genrmi
    procedure psb_damax, psb_damaxv, psb_damax_vect
  end interface

  interface psb_normi
    procedure psb_damax, psb_damaxv, psb_damax_vect
  end interface
#endif

  interface psb_geamaxs
    subroutine psb_damaxvs(res, x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
    end subroutine psb_damaxvs

    subroutine psb_dmamaxs(res, x, desc_a, info, jx, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res(:)
      real(psb_dpk_), intent(in)      :: x(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: jx
      logical, intent(in), optional           :: global
    end subroutine psb_dmamaxs
  end interface

  interface psb_gemin
    function psb_dmin_vect(x, desc_a, info, global) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_dmin_vect
  end interface

  interface psb_geasum
    function psb_dasum(x, desc_a, info, jx, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: jx
      logical, intent(in), optional           :: global
      real(psb_dpk_)  :: psb_dasum
    end function psb_dasum

    function psb_dasumv(x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: psb_dasumv
    end function psb_dasumv
  
    function psb_dasum_vect(x, desc_a, info, global) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_dasum_vect
  end interface

  interface psb_geasums
    subroutine psb_dasumvs(res, x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
    end subroutine psb_dasumvs

    subroutine psb_dmasum(res, x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res(:)
      real(psb_dpk_), intent(in)      :: x(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
    end subroutine psb_dmasum
  end interface

#if !defined(PSB_HAVE_BUGGY_GENERICS)
  interface psb_genrm1
    procedure psb_dasum, psb_dasumv, psb_dasum_vect
  end interface
  
  interface psb_norm1
    procedure psb_dasum, psb_dasumv, psb_dasum_vect
  end interface
#endif

  interface psb_genrm2
    function psb_dnrm2(x, desc_a, info, jx, global) result(res)
      import :: psb_dpk_, psb_ipk_, psb_desc_type
      real(psb_dpk_), intent(in)      :: x(:, :)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      integer(psb_ipk_), optional, intent(in) :: jx
      logical, intent(in), optional           :: global
      real(psb_dpk_)  :: res
    end function psb_dnrm2

    function psb_dnrm2v(x, desc_a, info, global) result(res)
      import :: psb_dpk_, psb_ipk_, psb_desc_type
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_dnrm2v

    function psb_dnrm2_vect(x, desc_a, info, global) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_dnrm2_vect

    function psb_dnrm2_mvect_full(x, desc_a, info, global) result(res)
      import :: psb_d_multivect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_multivect_type), intent(inout) :: x
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional :: global
      real(psb_dpk_), allocatable :: res(:)
    end function psb_dnrm2_mvect_full

    function psb_dnrm2_mvect_idxs(x, idx_x, desc_a, info, global) result(res)
      import :: psb_d_multivect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_multivect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)             :: idx_x
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function psb_dnrm2_mvect_idxs

    function psb_dnrm2_weight_vect(x, w, desc_a, info, global, aux) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_d_vect_type), intent(inout)  :: w
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional                   :: global
      type(psb_d_vect_type), intent(inout), optional  :: aux
      real(psb_dpk_)  :: res
    end function psb_dnrm2_weight_vect

    function psb_dnrm2_weightmask_vect(x, w, idv, desc_a, info, global, aux) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout)  :: x
      type(psb_d_vect_type), intent(inout)  :: w
      type(psb_d_vect_type), intent(inout)  :: idv
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional                   :: global
      type(psb_d_vect_type), intent(inout), optional  :: aux
      real(psb_dpk_)  :: res
    end function psb_dnrm2_weightmask_vect
  end interface

#if !defined(PSB_HAVE_BUGGY_GENERICS)
  interface psb_norm2
    procedure psb_dnrm2, psb_dnrm2v, psb_dnrm2_vect, psb_dnrm2_mvect_full, psb_dnrm2_mvect_idxs, & 
            & psb_dnrm2_weight_vect, psb_dnrm2_weightmask_vect
  end interface
#endif

  interface psb_genrm2s
    subroutine psb_dnrm2vs(res, x, desc_a, info, global)
      import :: psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(out)     :: res
      real(psb_dpk_), intent(in)      :: x(:)
      type(psb_desc_type), intent(in) :: desc_a
      integer(psb_ipk_), intent(out)  :: info
      logical, intent(in), optional :: global
    end subroutine psb_dnrm2vs

    ! Distributed Frobenius norm of an array multivector.
    subroutine psb_dnrm2_mvect_array(res, x, desc, global)
      import :: psb_desc_type, psb_dpk_
      real(psb_dpk_), intent(out) :: res
      real(psb_dpk_), intent(in) :: x(:,:)
      type(psb_desc_type), intent(in) :: desc
      logical, intent(in), optional :: global
    end subroutine psb_dnrm2_mvect_array
  end interface

  interface psb_spnrmi
    function psb_dnrmi(a, desc_a, info, global)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: psb_dnrmi
    end function psb_dnrmi
  end interface

#if !defined(PSB_HAVE_BUGGY_GENERICS)
  interface psb_normi
    procedure psb_dnrmi
  end interface
#endif

  interface psb_spnrm1
    function psb_dspnrm1(a, desc_a, info, global)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: psb_dspnrm1
    end function psb_dspnrm1
  end interface

#if !defined(PSB_HAVE_BUGGY_GENERICS)
  interface psb_norm1
    procedure psb_dspnrm1
  end interface
#endif

  interface psb_spmm
    subroutine psb_dspmm(alpha, a, x, beta, y, desc_a, info, &
                        & trans, k, jx, jy, work, doswap)
      import :: psb_desc_type, psb_dspmat_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(in)     :: a
      real(psb_dpk_), intent(inout), target :: x(:, :), y(:, :)
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      integer(psb_ipk_), optional, intent(in)         :: k, jx, jy
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmm
    
    subroutine psb_dspmv(alpha, a, x, beta, y, desc_a, info, &
                        & trans, work, doswap)
      import :: psb_desc_type, psb_dspmat_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(in)     :: a
      real(psb_dpk_), intent(inout), target :: x(:), y(:)
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv
    
    subroutine psb_dspmv_vect(alpha, a, x, beta, y, desc_a, info, &
                              & trans, work, doswap)
      import :: psb_desc_type, psb_dspmat_type, psb_d_vect_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(in)     :: a
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv_vect
    
    subroutine psb_dspmv_mv(alpha, a, x, beta, y, idx_y, desc_a, info, &
                            & trans, work, doswap)
      import :: psb_desc_type, psb_dspmat_type, &
              & psb_d_vect_type, psb_d_multivect_type, &
              & psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(in)         :: a
      type(psb_d_vect_type), intent(inout)      :: x
      type(psb_d_multivect_type), intent(inout) :: y
      integer(psb_ipk_), intent(in)             :: idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv_mv

    subroutine psb_dspmv_vm(alpha, a, x, idx_x, beta, y, desc_a, info, &
                            & trans, work, doswap)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, &
              & psb_d_vect_type, psb_d_multivect_type
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(in)         :: a
      type(psb_d_multivect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)             :: idx_x
      type(psb_d_vect_type), intent(inout)      :: y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv_vm

    subroutine psb_dspmv_mm_idxs(alpha, a, x, idx_x, beta, y, idx_y, desc_a, info, &
                                & trans, work, doswap)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, psb_d_multivect_type
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(in)         :: a
      type(psb_d_multivect_type), intent(inout) :: x, y
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv_mm_idxs

    subroutine psb_dspmv_mm_full(alpha, a, x, beta, y, desc_a, info, &
                                & trans, work, doswap)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_d_multivect_type, psb_dspmat_type
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(in)         :: a
      type(psb_d_multivect_type), intent(inout) :: x, y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans
      real(psb_dpk_), optional, intent(inout), target :: work(:)
      logical, optional, intent(in)                   :: doswap
    end subroutine psb_dspmv_mm_full
  end interface

  interface psb_spsm
    subroutine psb_dspsm(alpha, t, x, beta, y, desc_a, info, &
                        & trans, scale, choice, diag, n, jx, jy, work)
      import :: psb_desc_type, psb_dspmat_type, psb_dpk_, psb_ipk_ 
      implicit none
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(in)     :: t
      real(psb_dpk_), intent(in), target    :: x(:, :)
      real(psb_dpk_), intent(inout), target :: y(:, :)
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      real(psb_dpk_), optional, intent(in), target    :: diag(:)
      integer(psb_ipk_), optional, intent(in)         :: n, jx, jy
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsm

    subroutine psb_dspsv(alpha, t, x, beta, y, desc_a, info, &
                        & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_dspmat_type, psb_dpk_, psb_ipk_
      implicit none
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(in)     :: t
      real(psb_dpk_), intent(in), target    :: x(:)
      real(psb_dpk_), intent(inout), target :: y(:)
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      real(psb_dpk_), optional, intent(in), target    :: diag(:)
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv

    subroutine psb_dspsv_vect(alpha, t, x, beta, y, desc_a, info, &
                            & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_d_vect_type, psb_dspmat_type, psb_dpk_, psb_ipk_
      implicit none
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_dspmat_type), intent(inout)  :: t
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      type(psb_d_vect_type), intent(inout), optional  :: diag
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv_vect

    subroutine psb_dspsv_mv(alpha, t, x, idx_x, beta, y, desc_a, info, &
                            & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, &
              & psb_d_multivect_type, psb_d_vect_type
      implicit none
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(inout)      :: t
      type(psb_d_multivect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)             :: idx_x
      type(psb_d_vect_type), intent(inout)      :: y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      type(psb_d_vect_type), intent(inout), optional  :: diag
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv_mv

    subroutine psb_dspsv_vm(alpha, t, x, beta, y, idx_y, desc_a, info, &
                            & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, &
              & psb_d_multivect_type, psb_d_vect_type
      implicit none
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(inout)      :: t
      type(psb_d_vect_type), intent(inout)      :: x
      type(psb_d_multivect_type), intent(inout) :: y
      integer(psb_ipk_), intent(in)             :: idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      type(psb_d_vect_type), intent(inout), optional  :: diag
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv_vm

    subroutine psb_dspsv_mm_full(alpha, t, x, beta, y, desc_a, info, &
                            & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, &
              & psb_d_multivect_type, psb_d_vect_type
      implicit none
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(inout)      :: t
      type(psb_d_multivect_type), intent(inout) :: x, y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      type(psb_d_vect_type), intent(inout), optional  :: diag
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv_mm_full

    subroutine psb_dspsv_mm_idxs(alpha, t, x, idx_x, beta, y, idx_y, desc_a, info, &
                            & trans, scale, choice, diag, work)
      import :: psb_desc_type, psb_dpk_, psb_ipk_, psb_dspmat_type, &
              & psb_d_multivect_type, psb_d_vect_type
      implicit none
      real(psb_dpk_), intent(in)                :: alpha, beta
      type(psb_dspmat_type), intent(inout)      :: t
      type(psb_d_multivect_type), intent(inout) :: x, y
      integer(psb_ipk_), intent(in)             :: idx_x, idx_y
      type(psb_desc_type), intent(in)           :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      character, optional, intent(in)                 :: trans, scale
      integer(psb_ipk_), optional, intent(in)         :: choice
      type(psb_d_vect_type), intent(inout), optional  :: diag
      real(psb_dpk_), optional, intent(inout), target :: work(:)
    end subroutine psb_dspsv_mm_idxs
  end interface

  interface psb_gemlt
    subroutine psb_dmlt_vect(x, y, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dmlt_vect

    subroutine psb_dmlt_vect2(alpha, x, y, beta, z, desc_a, info, &
                            & conjgx, conjgy)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      real(psb_dpk_), intent(in)            :: alpha, beta
      type(psb_d_vect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_vect2
    
    subroutine psb_dmlt_mvect_v_full(alpha, x, y, beta, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x
      class(psb_d_multivect_type), intent(inout)  :: y
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_v_full

    subroutine psb_dmlt_mvect_v_idxs(alpha, x, y, idx_y, beta, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x
      class(psb_d_multivect_type), intent(inout)  :: y
      integer(psb_ipk_), intent(in)               :: idx_y
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_v_idxs
    
    subroutine psb_dmlt_mvect_m_full(alpha, x, y, beta, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_multivect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_m_full

    subroutine psb_dmlt_mvect_m_idxs(alpha, x, idx_x, y, idx_y, beta, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_multivect_type), intent(inout)  :: x, y
      integer(psb_ipk_), intent(in)               :: idx_x, idx_y
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_m_idxs
    
    subroutine psb_dmlt_mvect_vv_full_out(alpha, x, y, beta, z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x, y
      class(psb_d_multivect_type), intent(inout)  :: z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_vv_full_out

    subroutine psb_dmlt_mvect_vv_idxs_out(alpha, x, y, beta, z, idx_z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x, y
      class(psb_d_multivect_type), intent(inout)  :: z
      integer(psb_ipk_), intent(in)               :: idx_z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_vv_idxs_out

    subroutine psb_dmlt_mvect_vm_full_out(alpha, x, y, beta, z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x
      class(psb_d_multivect_type), intent(inout)  :: y, z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_vm_full_out

    subroutine psb_dmlt_mvect_vm_idxs_out(alpha, x, y, idx_y, beta, z, idx_z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x
      class(psb_d_multivect_type), intent(inout)  :: y, z
      integer(psb_ipk_), intent(in)               :: idx_y, idx_z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_vm_idxs_out

    subroutine psb_dmlt_mvect_mm_full_out(alpha, x, y, beta, z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_multivect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_mm_full_out

    subroutine psb_dmlt_mvect_mm_idxs_out(alpha, x, idx_x, y, idx_y, beta, z, idx_z, desc_a, info, &
                                        & conjgx, conjgy)
      import :: psb_d_multivect_type, psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_multivect_type), intent(inout)  :: x, y, z
      integer(psb_ipk_), intent(in)               :: idx_x, idx_y, idx_z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_mm_idxs_out

    subroutine psb_dmlt_mvect_vm_ext(alpha, x, y, idx_y, beta, z, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_vect_type), intent(inout)       :: x, z
      class(psb_d_multivect_type), intent(inout)  :: y
      integer(psb_ipk_), intent(in)               :: idx_y
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_vm_ext

    subroutine psb_dmlt_mvect_mm_ext(alpha, x, idx_x, y, idx_y, beta, z, desc_a, info, &
                                    & conjgx, conjgy)
      import :: psb_d_vect_type, psb_d_multivect_type, &
              & psb_desc_type, psb_dpk_, psb_ipk_
      real(psb_dpk_), intent(in)                  :: alpha, beta
      class(psb_d_multivect_type), intent(inout)  :: x, y
      integer(psb_ipk_), intent(in)               :: idx_x, idx_y
      class(psb_d_vect_type), intent(inout)       :: z
      type(psb_desc_type), intent(in)             :: desc_a
      integer(psb_ipk_), intent(out)              :: info
      character(len=1), intent(in), optional  :: conjgx, conjgy
    end subroutine psb_dmlt_mvect_mm_ext
  end interface

  interface psb_gediv
    subroutine psb_ddiv_vect(x, y, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_ddiv_vect

    subroutine psb_ddiv_vect2(x, y, z, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_ddiv_vect2

    subroutine psb_ddiv_vect_check(x, y, desc_a, info, flag)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in) :: flag
    end subroutine psb_ddiv_vect_check

    subroutine psb_ddiv_vect2_check(x, y, z, desc_a, info, flag)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y, z
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in)                   :: flag
    end subroutine psb_ddiv_vect2_check
  end interface

  interface psb_geinv
    subroutine psb_dinv_vect(x, y, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dinv_vect

    subroutine psb_dinv_vect_check(x, y, desc_a, info, flag)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in) :: flag
    end subroutine psb_dinv_vect_check
  end interface

  interface psb_geabs
    subroutine psb_dabs_vect(x, y, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dabs_vect
  end interface

  interface psb_gecmp
    subroutine psb_dcmp_vect(x, c, z, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_d_vect_type), intent(inout) :: x, z
      real(psb_dpk_), intent(in)           :: c
      type(psb_desc_type), intent(in)      :: desc_a
      integer(psb_ipk_), intent(out)       :: info
    end subroutine psb_dcmp_vect

    subroutine psb_dcmp_spmatval(a, val, tol, desc_a, res, info)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_, psb_lpk_
      type(psb_dspmat_type), intent(inout)  :: a
      real(psb_dpk_), intent(in)            :: val
      real(psb_dpk_), intent(in)            :: tol
      type(psb_desc_type), intent(in)       :: desc_a
      logical, intent(out)                  :: res
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dcmp_spmatval

    subroutine psb_dcmp_spmat(a, b, tol, desc_a, res, info)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_lpk_, psb_ipk_
      type(psb_dspmat_type), intent(inout)  :: a, b
      real(psb_dpk_), intent(in)            :: tol
      type(psb_desc_type), intent(in)       :: desc_a
      logical, intent(out)                  :: res
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dcmp_spmat
  end interface

  interface psb_geaddconst
    subroutine psb_daddconst_vect(x, b, z, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout) :: x, z
      real(psb_dpk_), intent(in)           :: b
      type(psb_desc_type), intent(in)      :: desc_a
      integer(psb_ipk_), intent(out)       :: info
    end subroutine psb_daddconst_vect
  end interface

  interface psb_mask
    subroutine psb_dmask_vect(c, x, m, t, desc_a, info)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout)  :: c, x, m
      logical, intent(out)                  :: t
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
    end subroutine psb_dmask_vect
  end interface
  
  interface psb_minquotient
    function psb_dminquotient_vect(x, y, desc_a, info, global) result(res)
      import :: psb_d_vect_type, psb_desc_type, psb_ipk_, psb_dpk_
      type(psb_d_vect_type), intent(inout)  :: x, y
      type(psb_desc_type), intent(in)       :: desc_a
      integer(psb_ipk_), intent(out)        :: info
      logical, intent(in), optional :: global
      real(psb_dpk_)  :: res
    end function
  end interface

  interface psb_nnz
    function psb_dget_nnz(a, desc_a, info) result(res)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_, psb_lpk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      integer(psb_lpk_) :: res
    end function
  end interface

  interface psb_is_matupd
    function psb_d_is_matupd(a, desc_a, info) result(res)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      logical :: res
    end function
  end interface

  interface psb_is_matasb
    function psb_d_is_matasb(a, desc_a, info) result(res)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      logical :: res
    end function
  end interface

  interface psb_is_matbld
    function psb_d_is_matbld(a, desc_a, info) result(res)
      import :: psb_dspmat_type, psb_desc_type, psb_dpk_, psb_ipk_
      type(psb_dspmat_type), intent(in) :: a
      type(psb_desc_type), intent(in)   :: desc_a
      integer(psb_ipk_), intent(out)    :: info
      logical :: res
    end function
  end interface
end module psb_d_psblas_mod
