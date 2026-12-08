subroutine psb_dscg_vect(a, prec, b, x, s, eps, desc_a, info, &
                      & itmax, iter, err, itrace, istop, &
                      & base_type, eigext, Gram_solver, FGS_sweeps, alg_version)
  use psb_base_mod
  use psb_prec_mod
  use psb_d_linsolve_conv_mod
  use psb_linsolve_mod
  use psb_pMPK_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod
  use psb_d_cuda_sstep_mod
#endif

  implicit none
  type(psb_dspmat_type), intent(in)     :: a
  class(psb_dprec_type), intent(inout)  :: prec
  type(psb_d_vect_type), intent(inout)  :: b, x
  integer(psb_ipk_), intent(in)         :: s
  real(psb_dpk_), intent(in)            :: eps
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
  integer(psb_ipk_), optional, intent(out)  :: iter
  real(psb_dpk_), optional, intent(out)     :: err
  character, optional, intent(in)           :: base_type
  real(psb_dpk_), optional, intent(in)      :: eigext(2)
  character(len=3), optional, intent(in)    :: Gram_solver
  integer(psb_ipk_), optional, intent(in)   :: FGS_sweeps
  integer(psb_ipk_), optional, intent(in)   :: alg_version
  
  ! Local vars
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: istop_, itmax_, itrace_, FGS_sweeps_, alg_version_
  character(len=3)    :: base_type_, Gram_solver_
  integer(psb_ipk_)   :: err_act, np, me, debug_level, debug_unit, n_col, n_row
  integer(psb_lpk_)   :: mglob
  character(len=20)           :: name = 'psb_dscg'
  character(len=*), parameter :: methdbasename = 'sStepCG'
  character(len=20)           :: methdfullname

  type(psb_d_vect_type), pointer      :: r
  type(psb_d_multivect_type), pointer :: Z, Q, P, V, aux_mv
  real(psb_dpk_)                  :: cheb_coeff(3)
  integer(psb_ipk_)               :: itidx

  type(psb_itconv_type)         :: stopdat
  real(psb_dpk_)                :: derr

  real(psb_dpk_), allocatable, target :: aux_fa(:)

  ! Work space (r, the s-column multivectors Z, Q, P, V and the 3-column
  ! aux_mv). The saved one is kept between calls and rebuilt only when s, the
  ! number of local columns or the storage type change; a nested call, which
  ! finds it in use, or PSB_KRYLOV_KEEP_WORK=0 works on a local one, freed on
  ! exit. See get_work.
  type(psb_d_vect_type), save, target      :: ws_r
  type(psb_d_multivect_type), save, target :: ws_Z, ws_Q, ws_P, ws_V, ws_aux
  integer(psb_ipk_), save :: ws_s = -1, ws_ncol = -1
  logical, save           :: ws_busy = .false.
  type(psb_d_vect_type), target      :: lc_r
  type(psb_d_multivect_type), target :: lc_Z, lc_Q, lc_P, lc_V, lc_aux
  logical :: use_ws

  character(len=3), parameter   :: forwardGS = "FGS"
  character(len=3), parameter   :: lapackLU = "LLU"
  character(len=3), parameter   :: lapackCC = "LCC"

  integer(psb_ipk_), parameter  :: algV1 = 1
  integer(psb_ipk_), parameter  :: algV2 = 2

  class(psb_d_base_multivect_type), pointer :: mvect_mold
  class(psb_d_base_vect_type), pointer      :: vect_mold
  type(psb_d_base_multivect_type), target   :: mvect_base
  type(psb_d_base_vect_type), target        :: vect_base
#if defined(PSB_HAVE_CUDA)
  type(psb_d_multivect_cuda), target        :: mvect_cuda
  type(psb_d_vect_cuda), target             :: vect_cuda
#endif
  
  ! Per-phase timers, printed at the end of the solve. The MPK may adds 'chebyshev', 'spmv' and 'precapply'.
  logical, parameter :: doTiming = .false.
  integer(psb_ipk_), save :: timer_session_depth
  integer(psb_ipk_), save :: timer_idx_axpby, timer_idx_mpk, timer_idx_dotloc, timer_idx_dotred, &
                            & timer_idx_GEMM, timer_idx_gramfact, timer_idx_gramsolve

  info = psb_success_
  use_ws = .false.
  call psb_erractionsave(err_act)

  if(doTiming) then
    timer_session_depth = psb_enter_timer_session()
    if(timer_session_depth == 1) call psb_init_timers(10_psb_ipk_)
    timer_idx_axpby     = psb_get_timer_idx('axpby')
    timer_idx_mpk       = psb_get_timer_idx('mpk')
    timer_idx_dotloc    = psb_get_timer_idx('dot loc')
    timer_idx_dotred    = psb_get_timer_idx('dot red')
    timer_idx_GEMM      = psb_get_timer_idx('GEMM')
    timer_idx_gramfact  = psb_get_timer_idx('gram fact')
    timer_idx_gramsolve = psb_get_timer_idx('gram solve')
  end if
  
  debug_unit  = psb_get_debug_unit()
  debug_level = psb_get_debug_level()

  ctxt = desc_a%get_context()
  call psb_info(ctxt, me, np)
  if(debug_level >= psb_debug_ext_) &
       & write(debug_unit, *) me, ' ', trim(name), ': from psb_info ', np
  
  if(s < 1) then
    info = psb_err_iarg_invalid_value_
    call psb_errpush(info, name)
    goto 9999
  endif

  if((.not. allocated(b%v)) .or. (.not.allocated(x%v))) then 
    info = psb_err_invalid_vect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  istop_ = 2
  if(present(istop)) istop_ = istop
  
  !  ISTOP_ = 1:  Normwise backward error, infinity norm 
  !  ISTOP_ = 2:  ||r||/||b||, 2-norm 
  if((istop_ < 1 ) .or. (istop_ > 2 )) then
    info = psb_err_invalid_istop_
    if(present(err)) err = info
    call psb_errpush(info, name, i_err = (/istop_/))
    goto 9999
  endif

  itmax_ = 1000
  if(present(itmax)) itmax_ = itmax

  itrace_ = 0
  if(present(itrace)) itrace_ = itrace

  base_type_ = "C"
  if(present(base_type)) base_type_ = base_type

  Gram_solver_ = lapackCC
  if(present(Gram_solver)) Gram_solver_ = Gram_solver
  
  FGS_sweeps_ = 30
  if(present(FGS_sweeps)) FGS_sweeps_ = FGS_sweeps

  alg_version_ = algV2
  if(present(alg_version)) alg_version_ = alg_version

  write(methdfullname, '(A, A, I0, "(", I0, ")")') methdbasename, 'v', alg_version_, s

  mglob = desc_a%get_global_rows()
  n_row = desc_a%get_local_rows()
  n_col = desc_a%get_local_cols()

  call psb_chkvect(mglob, lone, x%get_nrows(), lone, lone, desc_a, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name,  a_err = 'psb_chkvect on x')
    goto 9999
  end if

  call psb_chkvect(mglob, lone, b%get_nrows(), lone, lone, desc_a, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_    
    call psb_errpush(info, name, a_err='psb_chkvect on b')
    goto 9999
  end if

  !Select mold
#if defined(PSB_HAVE_CUDA)
  select type(in_v => x%v)
    type is(psb_d_vect_cuda)
      mvect_mold  => mvect_cuda
      vect_mold   => vect_cuda
    
    class default
      mvect_mold  => mvect_base
      vect_mold  => vect_base
  end select
#else
  mvect_mold => mvect_base
  vect_mold  => vect_base
#endif
  
  ! Work space, zeroed as the previous geall/geasb left it
  call get_work()

  if(info /= psb_success_) then
    info = psb_err_from_subroutine_ 
    call psb_errpush(info, name)
    goto 9999
  end if

  ! First residual calculation
  call psb_geaxpby(done, b, dzero, r, desc_a, info)
  if(info == psb_success_) call psb_spmm(-done, a, x, done, r, desc_a, info)
  if(info /= psb_success_) then 
    info = psb_err_from_subroutine_ 
    call psb_errpush(info, name)
    goto 9999
  end if

  ! Init converence
  call psb_init_conv(methdfullname, istop_, itrace_, itmax_, a, x, b, eps, desc_a, stopdat, info)
  if(info /= psb_success_) then 
    info = psb_err_from_subroutine_ 
    call psb_errpush(info, name)
    goto 9999
  end if
  
  ! Chebyshev coefficient calculation
  select case (base_type_)
    case("M")
      cheb_coeff = dzero
    case("C")
      cheb_coeff = psb_d_chebyshev_coefficients(a, prec, desc_a, info, eigext)
    case default
      info = psb_err_invalid_input_ 
      call psb_errpush(info, name)
      goto 9999
  end select

  if(info /= psb_success_) then 
    info = psb_err_from_subroutine_ 
    call psb_errpush(info, name)
    goto 9999
  end if

  select case (alg_version_)
    case(1)
      call inner_dscg_v1()
    case(2)
      call inner_dscg_v2()
    case default
      info = psb_err_invalid_input_ 
      call psb_errpush(info, name)
      goto 9999
  end select

  if(info /= psb_success_) then  
    call psb_errpush(info, name)
    goto 9999
  end if

  call psb_end_conv(methdfullname, itidx, desc_a, stopdat, info, derr, iter)
  if(present(err)) err = derr
  if(present(iter)) iter = iter * s

  call release_work()

  if(info /= psb_success_) then
    call psb_errpush(info,name)
    goto 9999
  end if

  if(doTiming) then
    timer_session_depth = psb_exit_timer_session()
    if(timer_session_depth == 0) call psb_print_timers(ctxt)
  end if

  call psb_erractionrestore(err_act)
  return

9999 call release_work()
  call psb_error_handler(err_act)
  return

contains
  !
  ! Point r, Z, Q, P, V, aux_mv to the saved work space (rebuilt if it does not
  ! fit this call) or, when that is in use or disabled, to a local one. The
  ! objects are built directly with the molds (geasb with scratch: no host
  ! copy and no halo exchange) and zeroed on every call.
  !
  subroutine get_work()
    use_ws = keep_work() .and. (.not. ws_busy)
    if(use_ws) then
      ws_busy = .true.
      if(.not. ws_fits()) then
        call free_ws()
        call build_work(ws_r, ws_Z, ws_Q, ws_P, ws_V, ws_aux)
        if(info == psb_success_) then
          ws_s    = s
          ws_ncol = n_col
        end if
      end if
      r => ws_r
      Z => ws_Z
      Q => ws_Q
      P => ws_P
      V => ws_V
      aux_mv => ws_aux
    else
      if(.not. ws_busy) call free_ws()
      call build_work(lc_r, lc_Z, lc_Q, lc_P, lc_V, lc_aux)
      r => lc_r
      Z => lc_Z
      Q => lc_Q
      P => lc_P
      V => lc_V
      aux_mv => lc_aux
    end if
    if(info == psb_success_) then
      call r%zero()
      call Z%zero()
      call Q%zero()
      call P%zero()
      call V%zero()
      call aux_mv%zero()
    end if
  end subroutine get_work

  subroutine build_work(wr, wz, wq, wp, wv, wa)
    type(psb_d_vect_type), intent(inout)      :: wr
    type(psb_d_multivect_type), intent(inout) :: wz, wq, wp, wv, wa

    call psb_geasb(wr, desc_a, info, mold = vect_mold, scratch = .true.)
    if(info == psb_success_) call psb_geasb(wz, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(wq, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(wp, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(wv, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(wa, desc_a, info, mold = mvect_mold, scratch = .true., n = 3)
  end subroutine build_work

  logical function ws_fits()
    ws_fits = (ws_s == s) .and. (ws_ncol == n_col)
    if(ws_fits) ws_fits = allocated(ws_r%v) .and. allocated(ws_Z%v) .and. allocated(ws_Q%v) &
                       & .and. allocated(ws_P%v) .and. allocated(ws_V%v) .and. allocated(ws_aux%v)
    if(ws_fits) ws_fits = same_type_as(ws_r%v, vect_mold) .and. same_type_as(ws_Z%v, mvect_mold)
  end function ws_fits

  subroutine free_ws()
    integer(psb_ipk_) :: linfo
    if(allocated(ws_r%v))   call ws_r%free(linfo)
    if(allocated(ws_Z%v))   call ws_Z%free(linfo)
    if(allocated(ws_Q%v))   call ws_Q%free(linfo)
    if(allocated(ws_P%v))   call ws_P%free(linfo)
    if(allocated(ws_V%v))   call ws_V%free(linfo)
    if(allocated(ws_aux%v)) call ws_aux%free(linfo)
    ws_s    = -1
    ws_ncol = -1
  end subroutine free_ws

  ! End of the solve (or error): the saved work space stays allocated and
  ! becomes free for the next call, a local one is released
  subroutine release_work()
    integer(psb_ipk_) :: linfo
    if(use_ws) then
      ws_busy = .false.
      use_ws  = .false.
    else
      if(allocated(lc_r%v))   call lc_r%free(linfo)
      if(allocated(lc_Z%v))   call lc_Z%free(linfo)
      if(allocated(lc_Q%v))   call lc_Q%free(linfo)
      if(allocated(lc_P%v))   call lc_P%free(linfo)
      if(allocated(lc_V%v))   call lc_V%free(linfo)
      if(allocated(lc_aux%v)) call lc_aux%free(linfo)
    end if
  end subroutine release_work

  ! PSB_KRYLOV_KEEP_WORK=0 (or n/N/f/F) frees the work space at every call
  ! instead of keeping it; read once
  logical function keep_work()
    logical, save     :: done = .false., keep = .true.
    character(len=8)  :: val
    integer           :: ln, st
    if(.not. done) then
      call get_environment_variable('PSB_KRYLOV_KEEP_WORK', val, length = ln, status = st)
      if((st == 0) .and. (ln > 0)) keep = (index('0nNfF', val(1:1)) == 0)
      done = .true.
    end if
    keep_work = keep
  end function keep_work

  subroutine inner_dscg_v1()
    real(psb_dpk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :)
    integer(psb_ipk_), allocatable  :: pW(:)
  
    allocate(alpha(s), beta(s, s), W(s, s), pW(s), temp_fa(s, s + 1), aux_fa(4*n_col), stat = info)

    ! First matrix power kernel
    if(doTiming) call psb_tic(timer_idx_mpk)
    call psb_pMPK(a, prec, r, P, V, s, desc_a, info, base_type = base_type_, &
                    & alpha = cheb_coeff(1), beta = cheb_coeff(2), gamma = cheb_coeff(3), &
                    & mvec_temp = aux_mv, farr_temp = aux_fa)
    if(doTiming) call psb_toc(timer_idx_mpk)
    if(info /= psb_success_) then 
      info = psb_err_from_subroutine_ 
      return
    end if

    ! Loop until convergence (or maxiter)
    do itidx = 1, itmax_
      ! Compute matrix W and rhs for alpha
      if(doTiming) call psb_tic(timer_idx_dotloc)
      call psb_gedots(P, V, temp_fa(:, 1 : s), desc_a, info, global = .false.)
      call psb_gedots(P, r, temp_fa(:, s + 1), desc_a, info, global = .false.)
      if(doTiming) call psb_toc(timer_idx_dotloc)
      if(doTiming) call psb_tic(timer_idx_dotred)
      call psb_sum(desc_a%get_context(), temp_fa)
      if(doTiming) call psb_toc(timer_idx_dotred)
      W = temp_fa(:, 1 : s)
      alpha = temp_fa(:, s + 1)

      ! Factor matrix W (if soving with LU or Cholesky factorization)
      if(doTiming) call psb_tic(timer_idx_gramfact)
      if(Gram_solver_ == lapackLU) call dgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call dpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call dgetrs('N', s, 1, W, s, pW, alpha, s, info)
        case(lapackCC);   call dpotrs('L', s, 1, W, s, alpha, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update solution and residual
      if(doTiming) call psb_tic(timer_idx_axpby)
      call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)
      call psb_geaxpby(V, -alpha, r, desc_a, info, upd_flag = .true.)
      if(doTiming) call psb_toc(timer_idx_axpby)

      ! Check convergence. 
      if(psb_check_conv(methdfullname, itidx, x, r, desc_a, stopdat, info)) exit
      
      ! Matrix power kernel
      if(doTiming) call psb_tic(timer_idx_mpk)
      call psb_pMPK(a, prec, r, Z, Q, s, desc_a, info, base_type = base_type_, &
                    & alpha = cheb_coeff(1), beta = cheb_coeff(2), gamma = cheb_coeff(3), &
                    & mvec_temp = aux_mv, farr_temp = aux_fa)
      if(doTiming) call psb_toc(timer_idx_mpk)

      ! Compute rhs for beta
      if(doTiming) call psb_tic(timer_idx_dotloc)
      call psb_gedots(P, Q, beta, desc_a, info, global = .true.)
      if(doTiming) call psb_toc(timer_idx_dotloc)
      beta = -beta;
      
      ! Solve for beta
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_2D(W, beta, FGS_sweeps_)
        case(lapackLU);   call dgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call dpotrs('L', s, s, W, s, beta, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update P and V. Use of temp_mv in needed because internal dgemm constraint
      if(doTiming) call psb_tic(timer_idx_axpby)
      call psb_geaxpby(P, beta, Z, desc_a, info, upd_flag = .true.)
      call psb_swap_multivect(P, Z, info) 
      call psb_geaxpby(V, beta, Q, desc_a, info, upd_flag = .true.)
      call psb_swap_multivect(V, Q, info)
      if(doTiming) call psb_toc(timer_idx_axpby)
    end do

    deallocate(alpha, beta, W, pW, temp_fa, aux_fa, stat = info)
  end subroutine

  subroutine inner_dscg_v2()
    real(psb_dpk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :), B2(:, :), c0(:)
    integer(psb_ipk_), allocatable  :: pW(:)
    logical :: rn2_fused, use_fused, on_dev, early_checked, x_pending
    character(len=8) :: env_val
    integer :: env_len, env_stat
    real(psb_dpk_) :: rn_last, rn_prev, rn_pred, rn_target
    ! An explicit test before the MPK when the predicted residual norm is
    ! below early_fac times the target (see below)
    real(psb_dpk_), parameter :: early_fac = 2.0_psb_dpk_

    ! With a 2-norm stopping criterion the residual norm is reduced together
    ! with the Gram data (column 2*s+2 of temp_fa): one global reduction per
    ! block instead of two. The test is then done after the next MPK, on the
    ! same residual and with the same iteration count; on exit that MPK is
    ! wasted, X and R are not changed by it.
    rn2_fused = psb_conv_uses_rn2(stopdat)
    ! To avoid most of the wasted MPK, the residual norm of the next block is
    ! predicted from the last two (geometric decrease); when the prediction
    ! is close to the target, or at ITMAX, the residual is tested before the
    ! MPK with an explicit norm (one more global reduction, in those blocks
    ! only), and the fused test is skipped in that block.
    rn_last   = -done
    rn_prev   = -done
    rn_target = dzero
    if(rn2_fused) rn_target = psb_conv_target_rn2(stopdat)

    ! Fused device kernels for the Gram data and the updates (CUDA vectors
    ! only, s <= 16; each call falls back to the generic path when it cannot
    ! be used). PSB_SSTEP_FUSED=0 disables them.
    ! With the fused residual norm, x = x + P*alpha is deferred to the update
    ! of P and V, where P is read anyway (x_pending, applied there or on exit
    ! from the loop, P and alpha being unchanged in between).
    use_fused = .false.
    x_pending = .false.
#if defined(PSB_HAVE_CUDA)
    use_fused = .true.
    call get_environment_variable('PSB_SSTEP_FUSED', env_val, env_len, env_stat)
    if((env_stat == 0) .and. (env_len > 0)) use_fused = (env_val(1:1) /= '0')
#endif
    allocate(alpha(s), beta(s, s), W(s, s), pW(s), temp_fa(s, 2*s + 2), B2(s, s), c0(s), aux_fa(4*n_col), stat = info)
    temp_fa = dzero
    ! First matrix power kernel
    if(doTiming) call psb_tic(timer_idx_mpk)
    call psb_pMPK(a, prec, r, P, V, s, desc_a, info, base_type = base_type_, &
                    & alpha = cheb_coeff(1), beta = cheb_coeff(2), gamma = cheb_coeff(3), &
                    & mvec_temp = aux_mv, farr_temp = aux_fa)
    if(doTiming) call psb_toc(timer_idx_mpk)
    if(info /= psb_success_) then 
      info = psb_err_from_subroutine_ 
      return
    end if

    ! Compute first Gram system components
    if(doTiming) call psb_tic(timer_idx_dotloc)
    call psb_gedots(P, V, temp_fa(:, 1 : s), desc_a, info, global = .false.)
    call psb_gedots(P, r, temp_fa(:, 2*s + 1), desc_a, info, global = .false.)
    if(doTiming) call psb_toc(timer_idx_dotloc)
    if(doTiming) call psb_tic(timer_idx_dotred)
    call psb_sum(desc_a%get_context(), temp_fa)
    if(doTiming) call psb_toc(timer_idx_dotred)

    W = temp_fa(:, 1 : s)
    alpha = temp_fa(:, 2*s + 1)

    ! Loop until convergence (or maxiter)
    do itidx = 1, itmax_
      ! Factor matrix W (if soving with LU or Cholesky factorization)
      if(doTiming) call psb_tic(timer_idx_gramfact)
      if(Gram_solver_ == lapackLU) call dgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call dpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call dgetrs('N', s, 1, W, s, pW, alpha, s, info)
        case(lapackCC);   call dpotrs('L', s, 1, W, s, alpha, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update solution and residual
      if(doTiming) call psb_tic(timer_idx_axpby)
      on_dev = .false.
#if defined(PSB_HAVE_CUDA)
      if(use_fused .and. rn2_fused) then
        on_dev    = psb_d_cuda_sstep_r(V, alpha, r, s, desc_a)
        x_pending = on_dev
      else if(use_fused) then
        on_dev = psb_d_cuda_sstep_xr(P, V, alpha, x, r, s, desc_a)
      end if
#endif
      if(.not. on_dev) then
        call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)
        call psb_geaxpby(V, -alpha, r, desc_a, info, upd_flag = .true.)
      end if
      if(doTiming) call psb_toc(timer_idx_axpby)

      ! Check convergence (here only without the fused residual norm)
      if(.not. rn2_fused) then
        if(psb_check_conv(methdfullname, itidx, x, r, desc_a, stopdat, info)) exit
      end if

      ! Early test with the fused residual norm, see above
      early_checked = .false.
      if(rn2_fused) then
        rn_pred = huge(done)
        if((rn_last > dzero) .and. (rn_prev > dzero)) rn_pred = rn_last * (rn_last / rn_prev)
        if((rn_pred <= early_fac * rn_target) .or. (itidx >= itmax_)) then
          early_checked = .true.
          if(psb_check_conv_rn2(methdfullname, itidx, psb_genrm2(r, desc_a, info), &
                              & desc_a, stopdat, info)) exit
        end if
      end if

      ! Matrix power kernel
      if(doTiming) call psb_tic(timer_idx_mpk)
      call psb_pMPK(a, prec, r, Z, Q, s, desc_a, info, base_type = base_type_, &
                    & alpha = cheb_coeff(1), beta = cheb_coeff(2), gamma = cheb_coeff(3), &
                    & mvec_temp = aux_mv, farr_temp = aux_fa)
      if(doTiming) call psb_toc(timer_idx_mpk)

      ! Compute dot products
      if(doTiming) call psb_tic(timer_idx_dotloc)
      on_dev = .false.
#if defined(PSB_HAVE_CUDA)
      ! One pass over [P Z r]^T [Q r], r . r included
      if(use_fused) on_dev = psb_d_cuda_sstep_gram(P, Z, r, Q, s, desc_a, temp_fa)
#endif
      if(.not. on_dev) then
        call psb_gedots(P, Q, temp_fa(:, 1 : s), desc_a, info, global = .false.)
        call psb_gedots(Z, Q, temp_fa(:, s+1 : 2*s), desc_a, info, global = .false.)
        call psb_gedots(Z, r, temp_fa(:, 2*s + 1), desc_a, info, global = .false.)
        if(rn2_fused) temp_fa(1, 2*s + 2) = psb_genrm2(r, desc_a, info, global = .false.)**2
      end if
      if(doTiming) call psb_toc(timer_idx_dotloc)
      if(doTiming) call psb_tic(timer_idx_dotred)
      call psb_sum(desc_a%get_context(), temp_fa)
      if(doTiming) call psb_toc(timer_idx_dotred)

      ! Check convergence on the residual norm reduced with the Gram data
      if(rn2_fused) then
        rn_prev = rn_last
        rn_last = sqrt(max(temp_fa(1, 2*s + 2), dzero))
        if(.not. early_checked) then
          if(psb_check_conv_rn2(methdfullname, itidx, rn_last, desc_a, stopdat, info)) exit
        end if
      end if

      !Compute new rhs for beta
      B2 = -temp_fa(:, 1 : s)

      ! Solve for beta
      beta = B2
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_2D(W, beta, FGS_sweeps_)
        case(lapackLU);   call dgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call dpotrs('L', s, s, W, s, beta, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update P and V. Use of temp_mv in needed because internal dgemm constraint
      if(doTiming) call psb_tic(timer_idx_axpby)
      on_dev = .false.
#if defined(PSB_HAVE_CUDA)
      if(use_fused .and. x_pending) then
        on_dev = psb_d_cuda_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, desc_a)
        if(on_dev) x_pending = .false.
      else if(use_fused) then
        on_dev = psb_d_cuda_sstep_upd2(P, Z, V, Q, beta, s, desc_a)
      end if
#endif
      if(.not. on_dev) then
        if(x_pending) then
          call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)
          x_pending = .false.
        end if
        call psb_geaxpby(P, beta, Z, desc_a, info, upd_flag = .true.)
        call psb_geaxpby(V, beta, Q, desc_a, info, upd_flag = .true.)
      end if
      call psb_swap_multivect(P, Z, info) 
      call psb_swap_multivect(V, Q, info)
      if(doTiming) call psb_toc(timer_idx_axpby)
      
      !Compute new Gram matrix
      W = temp_fa(:, s+1 : 2*s)
      if(doTiming) call psb_tic(timer_idx_GEMM)
      call dgemm('T', 'N', s, s, s, -done, beta, s, B2, s, done, W, s)
      if(doTiming) call psb_toc(timer_idx_GEMM)
      
      !Compute new rhs for alpha
      alpha = temp_fa(:, 2*s + 1)
    end do
    ! Deferred x update of the last block (exit after the residual update)
    if(x_pending) call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)

    deallocate(alpha, beta, W, pW, temp_fa, aux_fa, B2, c0, stat = info)
  end subroutine

  function psb_d_chebyshev_coefficients(a, prec, desc, info, eigext) result(coeff)
    use psb_eigsolve_mod
    type(psb_dspmat_type), intent(in)     :: a
    class(psb_dprec_type), intent(inout)  :: prec
    type(psb_desc_type), intent(in)       :: desc
    integer(psb_ipk_), intent(out)        :: info
    real(psb_dpk_), optional, intent(in)  :: eigext(2)
    
    real(psb_dpk_) :: lambda_max, lambda_min
    real(psb_dpk_) :: coeff(3)

    info = psb_success_

    if(present(eigext)) then
      lambda_min = eigext(1)
      lambda_max = eigext(2)
    else 
      call psb_powermethod(a, prec, lambda_max, desc, info)
      lambda_min = dzero
    end if

    if(info /= psb_success_) then 
      info = psb_err_from_subroutine_
      return
    end if

    if(lambda_min < 0) then 
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    if(lambda_max < lambda_min) then 
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    coeff(1) = 2_psb_dpk_ / (lambda_max - lambda_min)
    coeff(2) = (lambda_max + lambda_min) / (lambda_max - lambda_min)
    coeff(3) = done
  end function psb_d_chebyshev_coefficients

  subroutine inner_solver_fgs_1D(M, rhs, num_iter)
    real(psb_dpk_), intent(in)    :: M(:, :)
    real(psb_dpk_), intent(inout) :: rhs(:)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    real(psb_dpk_)    :: sol(size(rhs))

    sol = dzero
    n = size(sol)
    do iter_idx = 1, num_iter
      do i = 1, n
        sol(i) = rhs(i)
        do j = 1, n
          if(j /= i) sol(i) = sol(i) - M(i, j) * sol(j)
        end do
        sol(i) = sol(i) / M(i, i)
      end do
    end do
    rhs = sol
  end subroutine inner_solver_fgs_1D

  subroutine inner_solver_fgs_2D(M, rhs, num_iter)
    real(psb_dpk_), intent(in)    :: M(:, :)
    real(psb_dpk_), intent(inout) :: rhs(:, :)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    real(psb_dpk_)    :: sol(size(rhs, 1), size(rhs, 2))

    sol = dzero
    n = size(sol, 1)
    do iter_idx = 1, num_iter
      do i = 1, n
        sol(i, :) = rhs(i, :)
        do j = 1, n
          if(j /= i) sol(i, :) = sol(i, :) - M(i, j) * sol(j, :)
        end do
        sol(i, :) = sol(i, :) / M(i, i)
      end do
    end do
    rhs = sol
  end subroutine inner_solver_fgs_2D
end subroutine psb_dscg_vect