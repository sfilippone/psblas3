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
! File: cbcg.F90
! Preconditioned Dubrulle-P block CG for A X = B.
! A and the fixed preconditioner must be symmetric/Hermitian positive definite.
! The columns of B need not be independent. QR completes the direction block
! to s orthonormal columns and the recurrence never solves with its R factor.
subroutine psb_cbcg_mvect(a, prec, b, x, eps, desc_a, info, &
                          & itmax, iter, err, itrace, istop)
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
  integer(psb_ipk_), optional, intent(in)    :: itmax, itrace, istop
  integer(psb_ipk_), optional, intent(out)   :: iter
  real(psb_spk_), optional, intent(out)       :: err

  ! Local data
  type(psb_c_multivect_type) :: p, w, r, z
  complex(psb_spk_), allocatable, target :: aux(:), temp(:,:)
  complex(psb_spk_), pointer, contiguous :: gram(:,:), gamma(:,:)
  complex(psb_spk_), allocatable :: delta(:,:), psi(:,:)
  real(psb_spk_), allocatable   :: bnorm(:)
  integer(psb_ipk_)    :: itmax_, istop_, itrace_, it, s, err_act, ierr, istat
  integer(psb_lpk_)    :: mglob
  integer(psb_mpk_)    :: ns, lapack_info
  type(psb_ctxt_type)  :: ctxt
  type(psb_itconv_type) :: stopdat
  real(psb_dpk_)       :: derr
  logical              :: finished
  character(len=*), parameter :: name = 'psb_cbcg_mvect', methdname = 'DP-BCG'

  ! Per-phase timers
  logical, parameter :: doTiming = .false.
  integer(psb_ipk_), save :: timer_session_depth
  integer(psb_ipk_), save :: timer_idx_axpby, timer_idx_papply, timer_idx_spmm, &
                            & timer_idx_dot, timer_idx_qr, timer_idx_gram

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
  if((s < 1).or.(s > mglob).or.(s /= x%get_ncols()).or. &
   & (2_psb_epk_*s*s > huge(0_psb_mpk_))) then
    info = psb_err_invalid_mvect_size_
    call psb_errpush(info, name, a_err = 'Invalid block width', i_err = (/s/))
    goto 9999
  else if(.not. psb_is_valid_istop(istop_)) then
    info = psb_err_invalid_istop_
    call psb_errpush(info, name, i_err = (/istop_/))
    goto 9999
  else if((itmax_ < 0).or.(eps < szero).or.(mglob /= desc_a%get_global_cols())) then
    info = psb_err_invalid_input_
    call psb_errpush(info, name)
    goto 9999
  end if

  call psb_chkvect(mglob, lone, x%get_nrows(), lone, lone, desc_a, info)
  if(info == psb_success_) call psb_chkvect(mglob, lone, b%get_nrows(), lone, lone, desc_a, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_chkvect')
    goto 9999
  end if

  if(doTiming) then
    timer_session_depth = psb_enter_timer_session()
    if(timer_session_depth == 1) call psb_init_timers(6_psb_ipk_)
    timer_idx_axpby  = psb_get_timer_idx('axpby')
    timer_idx_spmm   = psb_get_timer_idx('spmm')
    timer_idx_papply = psb_get_timer_idx('precapply')
    timer_idx_dot    = psb_get_timer_idx('dot')
    timer_idx_qr     = psb_get_timer_idx('qr')
    timer_idx_gram   = psb_get_timer_idx('gram solve')
  end if

  ns = int(s,psb_mpk_)
  allocate(aux(4*desc_a%get_local_cols()), temp(s,2*s), delta(s,s), psi(s,s), bnorm(s), stat = info)
  if(info /= psb_success_) then
    info = psb_err_alloc_dealloc_
    call psb_errpush(info, name)
    goto 9998
  end if
  call psb_geasb(p, desc_a, info, mold = x%v, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(w, desc_a, info, mold = x%v, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(r, desc_a, info, mold = x%v, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(z, desc_a, info, mold = x%v, scratch = .true., n = s)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_geasb')
    goto 9998
  end if
  ! Device scratch allocation leaves the assembly flag unset. Both buffers
  ! pass through QR as their storage is exchanged after each factorization.
  call p%set_asb()
  call z%set_asb()
  gram  => temp(:,1:s)
  gamma => temp(:,s+1:2*s)

  ! R_0 = B - A X_0
  it = 0
  call psb_geaxpby(cone, b, czero, r, desc_a, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_geaxpby')
    goto 9998
  end if
  call psb_spmm(-cone, a, x, cone, r, desc_a, info, work = aux)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_spmm')
    goto 9998
  end if
  call psb_init_conv(methdname, istop_, itrace_, itmax_, a, x, b, eps, &
                   & desc_a, stopdat, info, bnorm)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_init_conv')
    goto 9998
  end if

  iteration: do
    finished = psb_check_conv(methdname, it, x, r, desc_a, stopdat, info, bnorm)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_check_conv')
      goto 9998
    end if
    if(finished) exit iteration

    if(doTiming) call psb_tic(timer_idx_papply)
    call prec%apply(r, z, desc_a, info, work = aux)
    if(doTiming) call psb_toc(timer_idx_papply)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'prec%apply')
      goto 9998
    end if

    if(it > 0) then
      ! Reuse the previous Cholesky factor to solve G Delta = -W^H Z.
      if(doTiming) call psb_tic(timer_idx_dot)
      call psb_gedots(w, z, delta, desc_a, info)
      if(doTiming) call psb_toc(timer_idx_dot)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_gedots')
        goto 9998
      end if
      delta = -delta
      if(doTiming) call psb_tic(timer_idx_gram)
      call cpotrs('L', ns, ns, gram, ns, delta, ns, lapack_info)
      if(doTiming) call psb_toc(timer_idx_gram)
      if(lapack_info /= 0) goto 9980

      if(doTiming) call psb_tic(timer_idx_axpby)
      call psb_geaxpby(p, delta, z, desc_a, info, upd_flag = .true.)
      if(doTiming) call psb_toc(timer_idx_axpby)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err = 'psb_geaxpby')
        goto 9998
      end if
    end if

    ! P_0 = orth(Z_0), P_k = orth(Z_k + P_{k-1} Delta_k).
    if(doTiming) call psb_tic(timer_idx_qr)
    call psb_geqr(z, psi, desc_a, info, complete = .true.)
    if(doTiming) call psb_toc(timer_idx_qr)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geqr')
      goto 9998
    end if
    call psb_swap_multivect(p, z, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_swap_multivect')
      goto 9998
    end if

    if(doTiming) call psb_tic(timer_idx_spmm)
    call psb_spmm(cone, a, p, czero, w, desc_a, info, work = aux)
    if(doTiming) call psb_toc(timer_idx_spmm)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_spmm')
      goto 9998
    end if

    ! Reduce G = P^H W and P^H R together, as in s-step CG.
    if(doTiming) call psb_tic(timer_idx_dot)
    call psb_gedots(p, w, gram, desc_a, info, global = .false.)
    if(info == psb_success_) call psb_gedots(p, r, gamma, desc_a, info, global = .false.)
    if(info == psb_success_) call psb_sum(ctxt, temp)
    if(doTiming) call psb_toc(timer_idx_dot)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_gedots')
      goto 9998
    end if

    ! G Gamma = P^H R
    if(doTiming) call psb_tic(timer_idx_gram)
    call cpotrf('L', ns, gram, ns, lapack_info)
    if(lapack_info /= 0) then
      if(doTiming) call psb_toc(timer_idx_gram)
      info = psb_err_from_subroutine_ai_
      call psb_errpush(info, name, a_err = 'cpotrf', i_err = (/int(lapack_info,psb_ipk_)/))
      goto 9998
    end if
    call cpotrs('L', ns, ns, gram, ns, gamma, ns, lapack_info)
    if(doTiming) call psb_toc(timer_idx_gram)
    if(lapack_info /= 0) goto 9980

    if(doTiming) call psb_tic(timer_idx_axpby)
    call psb_geaxpby(p, gamma, x, desc_a, info, upd_flag = .true.)
    if(info == psb_success_) call psb_geaxpby(w, -gamma, r, desc_a, info, upd_flag = .true.)
    if(doTiming) call psb_toc(timer_idx_axpby)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_geaxpby')
      goto 9998
    end if
    it = it + 1
  end do iteration

  call psb_end_conv(methdname, it, desc_a, stopdat, info, derr, iter)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'psb_end_conv')
    goto 9998
  end if
  if(present(err)) err = derr
  goto 9998

9980 info = psb_err_from_subroutine_ai_
  call psb_errpush(info, name, a_err = 'cpotrs', i_err = (/int(lapack_info,psb_ipk_)/))

  ! Release all scratch multivectors without overwriting the solver error.
9998 call p%free(ierr)
  call w%free(istat)
  if(istat /= psb_success_) ierr = istat
  call r%free(istat)
  if(istat /= psb_success_) ierr = istat
  call z%free(istat)
  if(istat /= psb_success_) ierr = istat

  if(doTiming) then
    timer_session_depth = psb_exit_timer_session()
    if((timer_session_depth == 0).and.(info == psb_success_)) call psb_print_timers(ctxt)
  end if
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
end subroutine psb_cbcg_mvect
