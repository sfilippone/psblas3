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
module psi_d_serial_mod
  use psb_const_mod, only : psb_i2pk_, psb_ipk_, psb_lpk_, psb_mpk_, psb_epk_, psb_dpk_

  interface psb_gelp 
    ! 2-D version
    subroutine psb_m_dgelp(trans, iperm, x, info)
      import
      implicit none
      character, intent(in)           :: trans
      integer(psb_mpk_), intent(in)   :: iperm(:)
      real(psb_dpk_), intent(inout)   :: x(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_m_dgelp

    subroutine psb_m_dgelpv(trans, iperm, x, info)
      import
      implicit none
      character, intent(in)           :: trans
      integer(psb_mpk_), intent(in)   :: iperm(:)
      real(psb_dpk_), intent(inout)   :: x(:)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_m_dgelpv

    subroutine psb_e_dgelp(trans, iperm, x, info)
      import
      implicit none
      character, intent(in)           :: trans
      integer(psb_epk_), intent(in)   :: iperm(:)
      real(psb_dpk_), intent(inout)   :: x(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_e_dgelp

    subroutine psb_e_dgelpv(trans, iperm, x, info)
      import
      implicit none
      character, intent(in)           :: trans
      integer(psb_epk_), intent(in)   :: iperm(:)
      real(psb_dpk_), intent(inout)   :: x(:)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psb_e_dgelpv
  end interface psb_gelp

  interface psb_geaxpby
    subroutine psi_daxpby(m, n, alpha, x, beta, y, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(inout)   :: y(:, :)
      real(psb_dpk_), intent(in)      :: alpha, beta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpby

    subroutine psi_daxpby2(m, n, alpha, x, beta, y, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(in)      :: y(:, :)
      real(psb_dpk_), intent(inout)   :: z(:, :)
      real(psb_dpk_), intent(in)      :: alpha, beta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpby2

    subroutine psi_daxpby3(m, n, alpha, x, beta, y, gamma, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(in)      :: y(:, :)
      real(psb_dpk_), intent(inout)   :: z(:, :)
      real(psb_dpk_), intent(in)      :: alpha, beta, gamma
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpby3

    subroutine psi_daxpbyv(m, alpha, x, beta, y, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:)
      real(psb_dpk_), intent(in)      :: alpha, beta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpbyv

    subroutine psi_daxpbyv2(m, alpha, x, beta, y, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      real(psb_dpk_), intent(in)      :: alpha, beta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpbyv2

    subroutine psi_daxpbyv3(m, alpha, x, beta, y, gamma, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      real(psb_dpk_), intent(in)      :: alpha, beta, gamma
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpbyv3

    subroutine psi_daxpbyv3_out(m, alpha, x, beta, y, gamma, z, w, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:)
      real(psb_dpk_), intent(in)      :: z(:)
      real(psb_dpk_), intent(inout)   :: w(:)
      real(psb_dpk_), intent(in)      :: alpha, beta, gamma
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpbyv3_out
    
    subroutine psi_daxpbymvc(m, n, alpha, x, beta, y, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:, :)
      real(psb_dpk_), intent(in)      :: alpha, beta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_daxpbymvc
  end interface psb_geaxpby

  interface psb_gemlt
    subroutine psi_dmlt(m, n, alpha, x, y, beta, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(inout)   :: y(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmlt

    subroutine psi_dmlt2(m, n, alpha, x, y, beta, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:, :)
      real(psb_dpk_), intent(in)      :: y(:, :)
      real(psb_dpk_), intent(inout)   :: z(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmlt2

    subroutine psi_dmltv(m, alpha, x, y, beta, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmltv

    subroutine psi_dmltv2(m, alpha, x, y, beta, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmltv2

    subroutine psi_dmltx(m, n, alpha, x, y, beta, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmltx

    subroutine psi_dmltx2(m, n, alpha, x, y, beta, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:, :)
      real(psb_dpk_), intent(inout)   :: z(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmltx2

    subroutine psi_dmlte2(m, n, alpha, x, y, beta, z, info)
      import :: psb_ipk_, psb_dpk_
      implicit none
      integer(psb_ipk_), intent(in)   :: m, n
      real(psb_dpk_), intent(in)      :: alpha, beta
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(in)      :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:, :)
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dmlte2
  end interface psb_gemlt

  interface psi_upd_xyz
    subroutine psi_d_upd_xyz(m, alpha, beta, gamma, delta, x, y, z, info)
      import
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      real(psb_dpk_), intent(in)      :: alpha, beta, gamma, delta
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_d_upd_xyz
  end interface psi_upd_xyz
  
  interface psi_xyzw
    subroutine psi_dxyzw(m, a, b, c, d, e, f, x, y, z, w, info)
      import
      implicit none
      integer(psb_ipk_), intent(in)   :: m
      real(psb_dpk_), intent(in)      :: x(:)
      real(psb_dpk_), intent(inout)   :: y(:)
      real(psb_dpk_), intent(inout)   :: z(:)
      real(psb_dpk_), intent(inout)   :: w(:)
      real(psb_dpk_), intent(in)      :: a, b, c, d, e, f
      integer(psb_ipk_), intent(out)  :: info
    end subroutine psi_dxyzw
  end interface psi_xyzw
  
  interface psi_gth
    subroutine psi_dgthmv(n, k, idx, alpha, x, beta, y)
      import
      implicit none
      integer(psb_mpk_) :: n, k
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: alpha, x(:, :), beta, y(:)
    end subroutine psi_dgthmv

    subroutine psi_dgthv(n, idx, alpha, x, beta, y)
      import
      implicit none
      integer(psb_mpk_) :: n
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: alpha, x(:), beta, y(:)
    end subroutine psi_dgthv

    subroutine psi_dgthzmv(n, k, idx, x, y)
      import
      implicit none
      integer(psb_mpk_) :: n, k
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:, :), y(:)
    end subroutine psi_dgthzmv

    subroutine psi_dgthzmm(n, k, idx, x, y)
      import
      implicit none
      integer(psb_mpk_) :: n, k
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:, :), y(:, :)
    end subroutine psi_dgthzmm

    subroutine psi_dgthzv(n, idx, x, y)
      import
      implicit none
      integer(psb_mpk_) :: n
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:), y(:)
    end subroutine psi_dgthzv
  end interface psi_gth

  interface psi_sct
    subroutine psi_dsctmm(n, k, idx, x, beta, y)
      import
      implicit none
      integer(psb_mpk_) :: n, k
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:, :), beta, y(:, :)
    end subroutine psi_dsctmm

    subroutine psi_dsctmv(n, k, idx, x, beta, y)
      import
      implicit none
      integer(psb_mpk_) :: n, k
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:), beta, y(:, :)
    end subroutine psi_dsctmv

    subroutine psi_dsctv(n, idx, x, beta, y)
      import
      implicit none
      integer(psb_mpk_) :: n
      integer(psb_ipk_) :: idx(:)
      real(psb_dpk_)    :: x(:), beta, y(:)
    end subroutine psi_dsctv
  end interface psi_sct

  interface psi_exscan
    subroutine psi_d_exscanv(n, x, info, shift)
      import
      implicit none
      integer(psb_ipk_), intent(in) :: n
      real(psb_dpk_), intent(inout) :: x(:)
      integer(psb_ipk_), intent(out) :: info
      real(psb_dpk_), intent(in), optional :: shift
    end subroutine psi_d_exscanv
  end interface psi_exscan

  !Dispach of axpy-like operations.
  interface get_axpbylike_code
    module procedure get_axpbylike_code1
    module procedure get_axpbylike_code2
    module procedure get_axpbylike_code3
  end interface get_axpbylike_code

contains
  function get_axpbylike_code1(var) result(code)
    use psb_const_mod, only : dzero, done
    implicit none
    real(psb_dpk_), intent(in) :: var
    integer(psb_ipk_) :: code

    code = 0_psb_ipk_
    if(var ==  done) code = 1_psb_ipk_
    if(var == dzero) code = 2_psb_ipk_
    if(var == -done) code = 3_psb_ipk_
  end function get_axpbylike_code1

  function get_axpbylike_code2(alpha, beta) result(code)
    implicit none
    real(psb_dpk_), intent(in) :: alpha, beta
    integer(psb_ipk_) :: code

    code = get_axpbylike_code1(alpha) &
            + ishft(get_axpbylike_code1(beta), 2)
  end function get_axpbylike_code2

  function get_axpbylike_code3(alpha, beta, gamma) result(code)
    implicit none
    real(psb_dpk_), intent(in) :: alpha, beta, gamma
    integer(psb_ipk_) :: code

    code = get_axpbylike_code1(alpha) &
            + ishft(get_axpbylike_code1(beta), 2) &
            + ishft(get_axpbylike_code1(gamma), 4)
  end function get_axpbylike_code3
end module psi_d_serial_mod