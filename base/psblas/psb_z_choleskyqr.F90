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
! Distributed Cholesky QR. Only the first Gram matrix may be shifted.
subroutine psb_z_choleskyqr(x, r, desc, info, k, s)
  use psb_base_mod, psb_protect_name => psb_z_choleskyqr
  use psb_z_base_multivect_mod, only : psb_z_qr_check_rank
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none
  type(psb_z_multivect_type), intent(inout) :: x
  complex(psb_dpk_), intent(inout) :: r(:,:)
  type(psb_desc_type), intent(in) :: desc
  integer(psb_ipk_), intent(out) :: info
  integer(psb_ipk_), optional, intent(in) :: k
  real(psb_dpk_), optional, intent(in) :: s

  character(len=*), parameter :: name = 'psb_z_choleskyqr'
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_) :: err_act
#ifdef PSB_HAVE_LAPACK
  integer(psb_mpk_) :: me, np, ns, lapack_info
  integer(psb_ipk_) :: n, nr, nc, step, passes, j, overlap, settings(4), limits(11)
  integer(psb_lpk_) :: m
  real(psb_dpk_) :: shift, shifts(2)
  complex(psb_dpk_), allocatable :: gram(:,:), factor(:,:), work(:)
  real(psb_dpk_), allocatable :: eigenvalues(:)
  real(psb_dpk_), allocatable :: rwork(:)
  external :: zheev
  external :: zpotrf, ztrmm
#endif

  call psb_erractionsave(err_act)
  ctxt = desc%get_context()
#ifdef PSB_HAVE_LAPACK
  info = psb_success_
  call psb_info(ctxt, me, np)
  if (me < 0 .or. np < 1) then
    info = psb_err_context_error_
    goto 9999
  end if

  passes = 2
  if (present(k)) passes = k
  shift = dzero
  if (present(s)) shift = s
  n = 0
  nr = 0
  nc = 0
  overlap = 0
  settings = 0
  if (psb_errstatus_fatal()) then
    info = psb_err_internal_error_
  else if (.not. desc%is_asb()) then
    info = psb_err_invalid_cd_state_
  else if (.not. allocated(x%v)) then
    info = psb_err_invalid_mvect_state_
  else if (.not. x%is_asb()) then
    info = psb_err_invalid_mvect_state_
  else if (passes < 1 .or. .not. ieee_is_finite(shift)) then
    info = psb_err_invalid_input_
  else if (shift < dzero) then
    info = psb_err_invalid_input_
  else
    n = x%get_ncols()
    m = desc%get_global_rows()
    nr = desc%get_local_rows()
    nc = desc%get_local_cols()
    if (nr < 0 .or. nc < nr .or. x%get_nrows() < nc .or. x%get_nrows() > huge(0_psb_mpk_) .or. &
        n < 0 .or. n > m .or. min(size(r,1,kind=psb_ipk_),size(r,2,kind=psb_ipk_)) < n .or. &
        int(n,psb_epk_)*int(n,psb_epk_) > huge(0_psb_mpk_)) info = psb_err_invalid_mvect_size_
    if (allocated(desc%ovrlap_elem)) overlap = size(desc%ovrlap_elem,1,kind=psb_ipk_)
    settings = [n, passes, merge(ione,izero,desc%is_repl()), merge(ione,izero,x%v%has_device_qr())]
  end if

  ! Agree on all collective operations, including ranks with no local rows.
  limits = [settings, -settings, overlap, nc-nr, info]
  call psb_max(ctxt, limits)
  info = limits(11)
  if (info /= psb_success_) goto 9999
  if (any(limits(1:4) /= -limits(5:8))) then
    info = psb_err_invalid_input_
    goto 9999
  end if
  if (n == 0) goto 9000
  if (passes == 3 .and. .not. present(s)) shift = -done
  shifts = [shift, -shift]
  call psb_max(ctxt, shifts)
  if (shifts(1) /= -shifts(2)) then
    info = psb_err_invalid_input_
    goto 9999
  end if

  ns = int(n,psb_mpk_)
  allocate(gram(n,n),factor(n,n),stat=info)
  if (info == 0 .and. me == psb_root_ .and. shift < dzero) then
    allocate(eigenvalues(n),work(3*n),rwork(3*n),stat=info)
  end if
  if (info /= 0) info = psb_err_alloc_dealloc_
  call psb_max(ctxt,info)
  if (info /= psb_success_) goto 9999

  ! The overlap correction in psb_gedots assumes identical shared rows.
  if (.not. desc%is_repl() .and. limits(9) > 0) then
    call psb_halo(x,desc,info,data=psb_comm_mov_)
    call psb_max(ctxt,info)
    if (info /= psb_success_) goto 9999
  end if

  do step = 1, passes
    call psb_gedots(x,x,gram,desc,info,global=.false.)
    call psb_max(ctxt,info)
    if (info /= psb_success_) goto 9999
    call psb_sum(ctxt,gram,root=psb_root_)

    if (me == psb_root_) then
      if (any(.not. ieee_is_finite(abs(gram)))) info = psb_err_invalid_mvect_state_
      if (step == 1 .and. info == psb_success_) then
        if (shift < dzero) then
          ! Fukaya et al., Algorithm 4.2. ||X||_2^2 = lambda_max(X^H X).
          ! The eigensolver overwrites its input, so reuse the storage for R.
          factor = gram
          call zheev('N','U',ns,factor,ns,eigenvalues,work,3*ns,rwork,lapack_info)
          if (lapack_info /= 0) then
            info = psb_err_from_subroutine_
          else
            shift = 11*real(n,psb_dpk_)*(real(m,psb_dpk_)+real(n,psb_dpk_)+done) &
                 * (epsilon(done)/2)*eigenvalues(n)
          end if
        end if
        do j = 1, n
          gram(j,j) = gram(j,j) + shift
        end do
      end if
      if (info == psb_success_) then
        call zpotrf('U',ns,gram,ns,lapack_info)
        if (lapack_info /= 0 .or. any(.not. ieee_is_finite(abs(gram)))) info = psb_err_invalid_mvect_state_
        do j = 1, n
          gram(j+1:n,j) = zzero
        end do
      end if
    end if
    call psb_bcast(ctxt,info)
    if (info /= psb_success_) goto 9999
    call psb_bcast(ctxt,gram)

    ! X_new T = X_old, hence R_new = T R_old.
    if (step == 1) then
      factor = gram
    else
      call ztrmm('L','U','N','N',ns,ns,zone,gram,ns,factor,ns)
    end if
    if (step == passes) call psb_z_qr_check_rank(factor,info)
    if (info == psb_success_) call x%trsm(nr,gram,info)
    call psb_max(ctxt,info)
    if (info /= psb_success_) goto 9999
  end do

  if (desc%is_repl()) then
    if (np > 1) then
      if (x%v%is_dev()) call x%sync()
      do j = 1, n
        call psb_bcast(ctxt,x%v%v(1:nr,j))
      end do
      call x%v%set_host()
    end if
  else
    if (limits(9) > 0) then
      call psb_halo(x,desc,info,data=psb_comm_mov_)
      call psb_max(ctxt,info)
      if (info /= psb_success_) goto 9999
    end if
    if (limits(10) > 0) then
      call psb_halo(x,desc,info)
      call psb_max(ctxt,info)
      if (info /= psb_success_) goto 9999
    end if
  end if
  r(1:n,1:n) = factor

9000 call psb_erractionrestore(err_act)
  return
#else
  info = psb_err_from_subroutine_
  call psb_errpush(info, name, a_err='Cholesky QR requires LAPACK')
  call psb_error_handler(ctxt, err_act)
  return
#endif

9999 call psb_errpush(info, name)
  call psb_error_handler(ctxt, err_act)
end subroutine psb_z_choleskyqr
