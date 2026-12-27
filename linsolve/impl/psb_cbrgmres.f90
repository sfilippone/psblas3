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
  integer(psb_ipk_) :: itmax_, istop_, itrace_, nl, nsteps, itx, i, j, s
  integer(psb_ipk_) :: err_act, ierr, istat, me, np
  integer(psb_lpk_) :: mglob
  integer(psb_mpk_) :: ns, ld
  type(psb_ctxt_type) :: ctxt
  type(psb_itconv_type) :: stopdat
  real(psb_dpk_) :: derr, rni
  character(len=1) :: trans_
  character(len=*), parameter :: name = 'psb_cbrgmres_mvect', methdname = 'BRGMRES'
  logical :: finished

  info = psb_success_
  call psb_erractionsave(err_act)
  ctxt = desc_a%get_context()
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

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

  if(.not. desc_a%is_asb()) then
    info = psb_err_invalid_cd_state_
    call psb_errpush(info, name)
    goto 9999
  end if
  if((.not. allocated(b%v)).or.(.not. allocated(x%v))) then
    info = psb_err_invalid_mvect_state_
  else if(b%is_bld().or.x%is_bld()) then
    info = psb_err_invalid_mvect_state_
  end if
  if(info /= psb_success_) then
    call psb_errpush(info, name, a_err = 'Unassembled multivector B or X')
    goto 9999
  end if

  mglob = desc_a%get_global_rows()
  s = b%get_ncols()
  if((s < 1).or.(s > mglob).or.(s /= x%get_ncols())) then
    info = psb_err_invalid_mvect_size_
    call psb_errpush(info, name, a_err = 'Invalid block width', i_err = (/s/))
    goto 9999
  else if(.not. psb_is_valid_istop(istop_)) then
    info = psb_err_invalid_istop_
    call psb_errpush(info, name, i_err = (/istop_/))
    goto 9999
  else if(nl <= 0) then
    info = psb_err_invalid_irst_
    call psb_errpush(info, name, i_err = (/nl/))
    goto 9999
  else if((itmax_ < 0).or.(eps < szero).or.(mglob /= desc_a%get_global_cols())) then
    info = psb_err_invalid_input_
    call psb_errpush(info, name)
    goto 9999
  end if

  nl = min(nl, itmax_)
  if(nl > mglob/s) nl = int(mglob/s,psb_ipk_)
  if((s > huge(0_psb_mpk_)/s).or.(nl >= huge(0_psb_mpk_)/s)) then
    info = psb_err_invalid_mvect_size_
    call psb_errpush(info, name, a_err = 'Block or restart size too large', i_err = (/s,nl/))
    goto 9999
  end if

  call psb_chkvect(mglob, lone, x%get_nrows(), lone, lone, desc_a, info)
  if(info == psb_success_) call psb_chkvect(mglob, lone, b%get_nrows(), lone, lone, desc_a, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_chkvect')
    goto 9999
  end if

  call psb_info(ctxt, me, np)
  ns = int(s,psb_mpk_)
  ld = int(nl+1,psb_mpk_)*ns
  allocate(aux(4*desc_a%get_local_cols()), v(nl+1), h(ld,nl*s), hij(s,s), &
         & cs(s,nl*s), sn(s,nl*s), rs(ld,s), rst(nl*s,s), bnorm(s), stat=info)
  if(info /= psb_success_) then
    info = psb_err_alloc_dealloc_
    call psb_errpush(info, name)
    goto 9999
  end if
  do i = 1, nl+1
    call psb_geasb(v(i), desc_a, info, mold=x%v, scratch=.true., n=s)
    if(info /= psb_success_) exit
    call v(i)%set_asb()
  end do
  if(info == psb_success_) call psb_geasb(w, desc_a, info, mold=x%v, scratch=.true., n=s)
  if(info == psb_success_) call psb_geasb(w1, desc_a, info, mold=x%v, scratch=.true., n=s)
  if(info == psb_success_) call psb_geasb(xt, desc_a, info, mold=x%v, scratch=.true., n=s)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_geasb')
    goto 9998
  end if
  call w%set_asb()

  call psb_init_conv(methdname, istop_, itrace_, itmax_, a, x, b, eps, &
                   & desc_a, stopdat, info, bnorm, trans_)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_init_conv')
    goto 9998
  end if
  itx = 0
  call check_residual(x)
  if(info /= psb_success_) goto 9998

  restart: do while(.not. finished)
    ! W holds the true residual. Initialize the reduced RHS with E_1 beta.
    rs = czero
    call psb_geqr(w, rs, desc_a, info, complete=.true.)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geqr')
      goto 9998
    end if
    call psb_swap_multivect(v(1), w, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_swap_multivect')
      goto 9998
    end if

    nsteps = min(nl, itmax_-itx)
    inner: do i = 1, nsteps
      call prec%apply(v(i), w1, desc_a, info, trans=trans_, work=aux)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'prec%apply')
        goto 9998
      end if
      call psb_spmm(cone, a, w1, czero, w, desc_a, info, trans=trans_, work=aux)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_spmm')
        goto 9998
      end if
      call mgs(i)
      if(info /= psb_success_) goto 9998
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
      if(info /= psb_success_) goto 9998
      call check_residual(xt)
      if(info /= psb_success_) goto 9998
      if(finished.or.(i == nsteps).or.(istop_ /= psb_istop_ani_)) then
        call psb_geaxpby(cone, xt, czero, x, desc_a, info)
        if(info /= psb_success_) then
          info = psb_err_from_subroutine_
          call psb_errpush(info, name, a_err = 'psb_geaxpby')
          goto 9998
        end if
        exit inner
      end if
    end do inner
  end do restart

  call psb_end_conv(methdname, itx, desc_a, stopdat, info, derr, iter)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_end_conv')
    goto 9998
  end if
  if(present(err)) err = derr

  ! Release all scratch multivectors without overwriting the solver error.
9998 ierr = psb_success_
  do i = 1, size(v)
    call v(i)%free(istat)
    if(istat /= psb_success_) ierr = istat
  end do
  call w%free(istat)
  if(istat /= psb_success_) ierr = istat
  call w1%free(istat)
  if(istat /= psb_success_) ierr = istat
  call xt%free(istat)
  if(istat /= psb_success_) ierr = istat
  if(info /= psb_success_) goto 9999
  if(ierr /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'multivect%free')
    goto 9999
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return

contains

  subroutine check_residual(xcur)
    type(psb_c_multivect_type), intent(inout) :: xcur

    call psb_geaxpby(cone, b, czero, w, desc_a, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geaxpby')
      return
    end if
    if((trans_ /= 'N').and.(size(desc_a%ovrlap_elem,1) > 0)) then
      ! A transposed product averages shared input rows. Protect the iterate.
      call psb_geaxpby(cone, xcur, czero, w1, desc_a, info)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_geaxpby')
        return
      end if
      call psb_spmm(-cone, a, w1, cone, w, desc_a, info, trans=trans_, work=aux)
    else
      call psb_spmm(-cone, a, xcur, cone, w, desc_a, info, trans=trans_, work=aux)
    end if
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_spmm')
      return
    end if
    finished = psb_check_conv(methdname, itx, xcur, w, desc_a, stopdat, info, bnorm)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_check_conv')
      return
    end if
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
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_gedots')
        return
      end if
      h(lo:k*s,first:last) = hij
      call psb_geaxpby(v(k), -hij, w, desc_a, info, upd_flag=.true.)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_geaxpby')
        return
      end if
    end do
    call psb_geqr(w, hij, desc_a, info, complete=.true.)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geqr')
      return
    end if
    call psb_swap_multivect(v(n+1), w, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_swap_multivect')
      return
    end if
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
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_geaxpby')
        return
      end if
    end do
    call prec%apply(w, w1, desc_a, info, trans=trans_, work=aux)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'prec%apply')
      return
    end if
    call psb_geaxpby(cone, x, cone, w1, xt, desc_a, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geaxpby')
      return
    end if
  end subroutine rebuildx

end subroutine psb_cbrgmres_mvect
