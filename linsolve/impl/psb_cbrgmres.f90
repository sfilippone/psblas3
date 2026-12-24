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
! File: psb_cbrgmres.f90
!
! Restarted block GMRES with fixed right preconditioning.
! IRST, ITMAX and ITER count block Arnoldi steps. Each step adds S columns
! to the band-Hessenberg matrix, where S is the number of right-hand sides.
! See Saad, Iterative Methods for Sparse Linear Systems, 2nd ed., Sec. 6.12.
!
subroutine psb_cbrgmres_mvect(a, prec, b, x, eps, desc_a, info, &
                              & itmax, iter, err, itrace, irst, istop, trans)
  use psb_base_mod
  use psb_prec_mod
  use psb_c_linsolve_conv_mod
  use psb_linsolve_mod
  implicit none
  type(psb_cspmat_type), intent(in)         :: a
  class(psb_cprec_type), intent(inout)      :: prec
  type(psb_c_multivect_type), intent(inout) :: b, x
  real(psb_spk_), intent(in)                  :: eps
  type(psb_desc_type), intent(in)            :: desc_a
  integer(psb_ipk_), intent(out)             :: info
  integer(psb_ipk_), optional, intent(in)    :: itmax, itrace, irst, istop
  integer(psb_ipk_), optional, intent(out)   :: iter
  real(psb_spk_), optional, intent(out)       :: err
  character(len=1), optional, intent(in)     :: trans

  ! Local data
  type(psb_c_multivect_type), allocatable :: v(:)
  type(psb_c_multivect_type) :: w, w1, xt
  complex(psb_spk_), allocatable :: aux(:), h(:,:), rs(:,:), rst(:,:), hij(:,:), sn(:,:)
  real(psb_spk_), allocatable   :: cs(:,:), bnorm(:)
  real(psb_spk_), external      :: scnrm2
  integer(psb_ipk_) :: itmax_, istop_, itrace_, nl, nsteps, itx, i, j, s, smin, smax
  integer(psb_ipk_) :: err_act, ierr, me, np
  integer(psb_lpk_) :: mglob
  integer(psb_mpk_) :: ns, ld
  type(psb_ctxt_type) :: ctxt
  type(psb_itconv_type) :: stopdat
  real(psb_dpk_) :: derr, rni
  character(len=1) :: trans_
  character(len=*), parameter :: name = 'psb_cbrgmres', methdname = 'BRGMRES'
  logical :: finished

  info = psb_success_
  call psb_erractionsave(err_act)
  ctxt = desc_a%get_context()
  call psb_info(ctxt, me, np)

  itmax_ = 1000
  if(present(itmax)) itmax_ = itmax
  itrace_ = 0
  if(present(itrace)) itrace_ = itrace
  istop_ = psb_get_istop_default()
  if(present(istop)) istop_ = istop
  nl = 10
  if(present(irst)) nl = irst
  trans_ = 'N'
  if(present(trans)) trans_ = psb_toupper(trans)

  ! Validate the block width before reducing any dense blocks.
  mglob = desc_a%get_global_rows()
  s = b%get_ncols()
  smin = s
  smax = s
  call psb_min(ctxt, smin)
  call psb_max(ctxt, smax)
  if(.not. desc_a%is_asb()) then
    info = psb_err_invalid_cd_state_
  else if((.not. allocated(b%v)).or.(.not. allocated(x%v))) then
    info = psb_err_invalid_mvect_state_
  else if(b%is_bld().or.x%is_bld()) then
    info = psb_err_invalid_mvect_state_
  else if((smin /= smax).or.(s < 1).or.(s > mglob).or.(s /= x%get_ncols())) then
    info = psb_err_invalid_mvect_size_
  else if(.not. psb_is_valid_istop(istop_)) then
    info = psb_err_invalid_istop_
  else if(nl <= 0) then
    info = psb_err_invalid_irst_
  else if((itmax_ < 0).or.(eps < szero).or.(mglob /= desc_a%get_global_cols())) then
    info = psb_err_invalid_input_
  else
    nl = min(nl, itmax_)
    if(nl > mglob/s) nl = int(mglob/s,psb_ipk_)
    if((s > huge(0_psb_mpk_)/s).or.(nl >= huge(0_psb_mpk_)/s)) info = psb_err_invalid_mvect_size_
    if(info == psb_success_) call psb_chkvect(mglob, lone, x%get_nrows(), lone, lone, desc_a, info)
    if(info == psb_success_) call psb_chkvect(mglob, lone, b%get_nrows(), lone, lone, desc_a, info)
  end if
  call psb_max(ctxt, info)
  if(info /= psb_success_) then
    select case(info)
      case(psb_err_invalid_irst_)
        call psb_errpush(info, name, i_err = (/nl/))
      case(psb_err_invalid_istop_)
        call psb_errpush(info, name, i_err = (/istop_/))
      case default
        call psb_errpush(info, name)
    end select
    goto 9999
  end if

  ns = int(s,psb_mpk_)
  ld = int(nl+1,psb_mpk_)*ns
  allocate(aux(4*desc_a%get_local_cols()), v(nl+1), h(ld,nl*s), hij(s,s), &
         & cs(s,nl*s), sn(s,nl*s), rs(ld,s), rst(nl*s,s), bnorm(s), stat=info)
  if(info /= psb_success_) info = psb_err_alloc_dealloc_
  do i = 1, nl+1
    if(info /= psb_success_) exit
    call psb_geasb(v(i), desc_a, info, mold=x%v, scratch=.true., n=s)
    if(info == psb_success_) call v(i)%set_asb()
  end do
  if(info == psb_success_) call psb_geasb(w, desc_a, info, mold=x%v, scratch=.true., n=s)
  if(info == psb_success_) call psb_geasb(w1, desc_a, info, mold=x%v, scratch=.true., n=s)
  if(info == psb_success_) call psb_geasb(xt, desc_a, info, mold=x%v, scratch=.true., n=s)
  call psb_max(ctxt, info)
  if(info /= psb_success_) goto 9999
  call w%set_asb()

  call psb_init_conv(methdname, istop_, itrace_, itmax_, a, x, b, eps, &
                   & desc_a, stopdat, info, bnorm, trans_)
  if(info /= psb_success_) goto 9999
  itx = 0
  call check_residual(x)
  if(info /= psb_success_) goto 9999

  restart: do while(.not. finished)
    ! W holds the true residual. Initialize the reduced RHS with E_1 beta.
    rs = czero
    call psb_geqr(w, rs, desc_a, info, complete=.true.)
    if(info == psb_success_) call psb_swap_multivect(v(1), w, info)
    if(info /= psb_success_) goto 9999

    nsteps = min(nl, itmax_-itx)
    inner: do i = 1, nsteps
      call prec%apply(v(i), w1, desc_a, info, trans=trans_, work=aux)
      if(info /= psb_success_) goto 9999
      call psb_spmm(cone, a, w1, czero, w, desc_a, info, trans=trans_, work=aux)
      if(info /= psb_success_) goto 9999
      call mgs(i)
      if(info /= psb_success_) goto 9999
      itx = itx + 1

      ! The trailing S rows of the rotated RHS give the column residual norms.
      ! For backward error, rebuild the trial iterate at every step.
      if((istop_ /= psb_istop_ani_).and.(i < nsteps)) then
        derr = dzero
        do j = 1, s
          rni = scnrm2(ns, rs(i*s+1,j), 1_psb_mpk_)
          if(bnorm(j) > szero) rni = rni/bnorm(j)
          derr = max(derr, rni)
        end do
        if(derr > eps) then
          if(itrace_ > 0) call log_conv(methdname, me, itx, itrace_, derr, done, stopdat%values(psb_ik_eps_))
          cycle inner
        end if
      end if

      ! Confirm convergence and carry the true residual into the next cycle.
      call rebuildx(i)
      if(info /= psb_success_) goto 9999
      call check_residual(xt)
      if(info /= psb_success_) goto 9999
      if(finished.or.(i == nsteps).or.(istop_ /= psb_istop_ani_)) then
        call psb_geaxpby(cone, xt, czero, x, desc_a, info)
        if(info /= psb_success_) goto 9999
        exit inner
      end if
    end do inner
  end do restart

  call psb_end_conv(methdname, itx, desc_a, stopdat, info, derr, iter)
  if(present(err)) err = derr

9999 continue
  if(allocated(v)) then
    do i = 1, size(v)
      call v(i)%free(ierr)
      if(info == psb_success_) info = ierr
    end do
  end if
  call w%free(ierr)
  if(info == psb_success_) info = ierr
  call w1%free(ierr)
  if(info == psb_success_) info = ierr
  call xt%free(ierr)
  if(info == psb_success_) info = ierr
  if(info /= psb_success_) then
    call psb_errpush(psb_err_from_subroutine_non_, name)
    call psb_error_handler(ctxt, err_act)
    return
  end if
  call psb_erractionrestore(err_act)
  return

contains

  subroutine check_residual(xcur)
    type(psb_c_multivect_type), intent(inout) :: xcur

    call psb_geaxpby(cone, b, czero, w, desc_a, info)
    if(info /= psb_success_) return
    if((trans_ /= 'N').and.(size(desc_a%ovrlap_elem,1) > 0)) then
      ! A transposed product averages shared input rows. Protect the iterate.
      call psb_geaxpby(cone, xcur, czero, w1, desc_a, info)
      if(info /= psb_success_) return
      call psb_spmm(-cone, a, w1, cone, w, desc_a, info, trans=trans_, work=aux)
    else
      call psb_spmm(-cone, a, xcur, cone, w, desc_a, info, trans=trans_, work=aux)
    end if
    if(info /= psb_success_) return
    finished = psb_check_conv(methdname, itx, xcur, w, desc_a, stopdat, info, bnorm)
  end subroutine check_residual

  ! One block modified Gram-Schmidt step and the incremental QR of H.
  subroutine mgs(n)
    integer(psb_ipk_), intent(in) :: n
    integer(psb_ipk_) :: first, last, k, col, row, offset, lo
    complex(psb_spk_) :: pivot

    first = (n-1)*s+1
    last = n*s
    do k = 1, n
      lo = (k-1)*s+1
      call psb_gedots(v(k), w, hij, desc_a, info)
      if(info /= psb_success_) return
      h(lo:k*s,first:last) = hij
      call psb_geaxpby(v(k), -hij, w, desc_a, info, upd_flag=.true.)
      if(info /= psb_success_) return
    end do
    call psb_geqr(w, hij, desc_a, info, complete=.true.)
    if(info == psb_success_) call psb_swap_multivect(v(n+1), w, info)
    if(info /= psb_success_) return
    h(last+1:last+s,first:last) = hij

    ! Saad, Sec. 6.12. Replay old rotations on the new block, then eliminate
    ! the S subdiagonals of each new column from bottom to top. Each new
    ! rotation acts on the remaining columns of this block and all S RHS.
    do k = 1, last
      col = max(first,k+1)
      do offset = s, 1, -1
        row = k+offset
        if(k >= first) then
          call clartg(h(row-1,k), h(row,k), cs(offset,k), sn(offset,k), pivot)
          h(row-1,k) = pivot
          h(row,k) = czero
          call crot(ns, rs(row-1,1), ld, rs(row,1), ld, cs(offset,k), sn(offset,k))
        end if
        if(col <= last) call crot(int(last-col+1,psb_mpk_), h(row-1,col), ld, h(row,col), ld, &
                                & cs(offset,k), sn(offset,k))
      end do
    end do
  end subroutine mgs

  ! Solve for all RHS together and apply the fixed right preconditioner once.
  subroutine rebuildx(n)
    integer(psb_ipk_), intent(in) :: n
    integer(psb_ipk_) :: k, m

    m = n*s
    do k = 1, m
      if(h(k,k) == czero) then
        info = psb_err_pivot_too_small_
        call psb_errpush(info, name, i_err=(/k/), a_err='BRGMRES triangular solve')
        return
      end if
    end do
    rst(1:m,:) = rs(1:m,:)
    call ctrsm('L', 'U', 'N', 'N', int(m,psb_mpk_), ns, cone, h, ld, rst, size(rst,1,kind=psb_mpk_))
    do k = 1, n
      hij = rst((k-1)*s+1:k*s,:)
      call psb_geaxpby(v(k), hij, w, desc_a, info, upd_flag=(k > 1))
      if(info /= psb_success_) return
    end do
    call prec%apply(w, w1, desc_a, info, trans=trans_, work=aux)
    if(info /= psb_success_) return
    call psb_geaxpby(cone, x, cone, w1, xt, desc_a, info)
  end subroutine rebuildx

end subroutine psb_cbrgmres_mvect
