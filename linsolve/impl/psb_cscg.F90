subroutine psb_cscg_vect(a, prec, b, x, s, eps, desc_a, info, &
                      & itmax, iter, err, itrace, istop, &
                      & base_type, eigext, Gram_solver, FGS_sweeps, alg_version)
  use psb_base_mod
  use psb_prec_mod
  use psb_c_linsolve_conv_mod
  use psb_linsolve_mod
  use psb_pMPK_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod
  use psb_c_cuda_sstep_mod
#endif

  implicit none
  type(psb_cspmat_type), intent(in)     :: a
  class(psb_cprec_type), intent(inout)  :: prec
  type(psb_c_vect_type), intent(inout)  :: b, x
  integer(psb_ipk_), intent(in)         :: s
  real(psb_spk_), intent(in)            :: eps
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
  integer(psb_ipk_), optional, intent(out)  :: iter
  real(psb_spk_), optional, intent(out)     :: err
  character, optional, intent(in)           :: base_type
  complex(psb_spk_), optional, intent(in)      :: eigext(2)
  character(len=3), optional, intent(in)    :: Gram_solver
  integer(psb_ipk_), optional, intent(in)   :: FGS_sweeps
  integer(psb_ipk_), optional, intent(in)   :: alg_version
  
  ! Local vars
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: istop_, itmax_, itrace_, FGS_sweeps_, alg_version_
  character(len=3)    :: base_type_, Gram_solver_
  integer(psb_ipk_)   :: err_act, np, me, debug_level, debug_unit, n_col, n_row
  integer(psb_lpk_)   :: mglob
  character(len=20)           :: name = 'psb_cscg'
  character(len=*), parameter :: methdbasename = 'sStepCG'
  character(len=20)           :: methdfullname

  type(psb_c_vect_type), pointer      :: r
  type(psb_c_multivect_type), pointer :: Z, Q, P, V, aux_mv
  complex(psb_spk_)                  :: cheb_coeff(3)
  integer(psb_ipk_)               :: itidx

  type(psb_itconv_type)         :: stopdat
  real(psb_dpk_)                :: derr

  complex(psb_spk_), allocatable, target :: aux_fa(:)

  ! Work space (r, the s-column multivectors Z, Q, P, V and the 3-column
  ! aux_mv). The saved one is kept between calls and rebuilt only when s, the
  ! number of local columns or the storage type change. A nested call, which
  ! finds it in use, or PSB_KRYLOV_KEEP_WORK=0 works on a local one, freed on
  ! exit. See get_work.
  type(psb_c_vect_type), save, target      :: saved_r
  type(psb_c_multivect_type), save, target :: saved_Z, saved_Q, saved_P, saved_V, saved_aux_mv
  integer(psb_ipk_), save :: saved_s = -1, saved_num_cols = -1
  logical, save           :: saved_work_in_use = .false.
  type(psb_c_vect_type), target      :: local_r
  type(psb_c_multivect_type), target :: local_Z, local_Q, local_P, local_V, local_aux_mv
  logical :: using_saved_work

  character(len=3), parameter   :: forwardGS = "FGS"
  character(len=3), parameter   :: lapackLU = "LLU"
  character(len=3), parameter   :: lapackCC = "LCC"

  integer(psb_ipk_), parameter  :: algV1 = 1
  integer(psb_ipk_), parameter  :: algV2 = 2

  class(psb_c_base_multivect_type), pointer :: mvect_mold
  class(psb_c_base_vect_type), pointer      :: vect_mold
  type(psb_c_base_multivect_type), target   :: mvect_base
  type(psb_c_base_vect_type), target        :: vect_base
#if defined(PSB_HAVE_CUDA)
  type(psb_c_multivect_cuda), target        :: mvect_cuda
  type(psb_c_vect_cuda), target             :: vect_cuda
#endif
  
  ! Per-phase timers, printed at the end of the solve. The MPK may adds 'chebyshev', 'spmv' and 'precapply'.
  logical, parameter :: doTiming = .false.
  integer(psb_ipk_), save :: timer_session_depth
  integer(psb_ipk_), save :: timer_idx_axpby, timer_idx_mpk, timer_idx_dotloc, timer_idx_dotred, &
                            & timer_idx_GEMM, timer_idx_gramfact, timer_idx_gramsolve

  info = psb_success_
  using_saved_work = .false.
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
    type is(psb_c_vect_cuda)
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
  call psb_geaxpby(cone, b, czero, r, desc_a, info)
  if(info == psb_success_) call psb_spmm(-cone, a, x, cone, r, desc_a, info)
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
      cheb_coeff = czero
    case("C")
      cheb_coeff = psb_c_chebyshev_coefficients(a, prec, desc_a, info, eigext)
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
  ! objects are built directly with the molds (geasb with scratch, so there is
  ! no host copy and no halo exchange) and zeroed on every call.
  !
  subroutine get_work()
    using_saved_work = keep_work() .and. (.not. saved_work_in_use)
    if(using_saved_work) then
      saved_work_in_use = .true.
      if(.not. saved_work_fits()) then
        call free_saved_work()
        call build_work(saved_r, saved_Z, saved_Q, saved_P, saved_V, saved_aux_mv)
        if(info == psb_success_) then
          saved_s    = s
          saved_num_cols = n_col
        end if
      end if
      r => saved_r
      Z => saved_Z
      Q => saved_Q
      P => saved_P
      V => saved_V
      aux_mv => saved_aux_mv
    else
      if(.not. saved_work_in_use) call free_saved_work()
      call build_work(local_r, local_Z, local_Q, local_P, local_V, local_aux_mv)
      r => local_r
      Z => local_Z
      Q => local_Q
      P => local_P
      V => local_V
      aux_mv => local_aux_mv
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

  subroutine build_work(work_r, work_Z, work_Q, work_P, work_V, work_aux_mv)
    type(psb_c_vect_type), intent(inout)      :: work_r
    type(psb_c_multivect_type), intent(inout) :: work_Z, work_Q, work_P, work_V, work_aux_mv

    call psb_geasb(work_r, desc_a, info, mold = vect_mold, scratch = .true.)
    if(info == psb_success_) call psb_geasb(work_Z, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(work_Q, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(work_P, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(work_V, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
    if(info == psb_success_) call psb_geasb(work_aux_mv, desc_a, info, mold = mvect_mold, scratch = .true., n = 3)
  end subroutine build_work

  logical function saved_work_fits()
    saved_work_fits = (saved_s == s) .and. (saved_num_cols == n_col)
    if(saved_work_fits) saved_work_fits = allocated(saved_r%v) .and. allocated(saved_Z%v) .and. allocated(saved_Q%v) &
                       & .and. allocated(saved_P%v) .and. allocated(saved_V%v) .and. allocated(saved_aux_mv%v)
    if(saved_work_fits) saved_work_fits = same_type_as(saved_r%v, vect_mold) .and. same_type_as(saved_Z%v, mvect_mold)
  end function saved_work_fits

  subroutine free_saved_work()
    integer(psb_ipk_) :: free_info
    if(allocated(saved_r%v))   call saved_r%free(free_info)
    if(allocated(saved_Z%v))   call saved_Z%free(free_info)
    if(allocated(saved_Q%v))   call saved_Q%free(free_info)
    if(allocated(saved_P%v))   call saved_P%free(free_info)
    if(allocated(saved_V%v))   call saved_V%free(free_info)
    if(allocated(saved_aux_mv%v)) call saved_aux_mv%free(free_info)
    saved_s    = -1
    saved_num_cols = -1
  end subroutine free_saved_work

  ! At the end of the solve (or on error) the saved work space stays allocated
  ! and becomes free for the next call, a local one is released
  subroutine release_work()
    integer(psb_ipk_) :: free_info
    if(using_saved_work) then
      saved_work_in_use = .false.
      using_saved_work  = .false.
    else
      if(allocated(local_r%v))   call local_r%free(free_info)
      if(allocated(local_Z%v))   call local_Z%free(free_info)
      if(allocated(local_Q%v))   call local_Q%free(free_info)
      if(allocated(local_P%v))   call local_P%free(free_info)
      if(allocated(local_V%v))   call local_V%free(free_info)
      if(allocated(local_aux_mv%v)) call local_aux_mv%free(free_info)
    end if
  end subroutine release_work

  ! PSB_KRYLOV_KEEP_WORK=0 (or n/N/f/F) frees the work space at every call
  ! instead of keeping it, the variable is read once
  logical function keep_work()
    logical, save     :: env_read = .false., keep_enabled = .true.
    character(len=8)  :: env_value
    integer           :: env_length, env_status
    if(.not. env_read) then
      call get_environment_variable('PSB_KRYLOV_KEEP_WORK', env_value, length = env_length, status = env_status)
      if((env_status == 0) .and. (env_length > 0)) keep_enabled = (index('0nNfF', env_value(1:1)) == 0)
      env_read = .true.
    end if
    keep_work = keep_enabled
  end function keep_work

  subroutine inner_dscg_v1()
    complex(psb_spk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :)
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
      if(Gram_solver_ == lapackLU) call cgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call cpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call cgetrs('N', s, 1, W, s, pW, alpha, s, info)
        case(lapackCC);   call cpotrs('L', s, 1, W, s, alpha, s, info)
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
        case(lapackLU);   call cgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call cpotrs('L', s, s, W, s, beta, s, info)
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
    complex(psb_spk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :), B2(:, :), c0(:)
    integer(psb_ipk_), allocatable  :: pW(:)
    logical :: fused_residual_norm, use_fused_kernels, done_on_device, early_test_done, x_update_pending
    character(len=8) :: env_value
    integer :: env_length, env_status
    real(psb_spk_) :: residual_norm_last, residual_norm_previous, residual_norm_predicted, residual_norm_target
    ! An explicit test before the MPK when the predicted residual norm is
    ! below early_test_factor times the target (see below)
    real(psb_spk_), parameter :: early_test_factor = 2.0_psb_spk_

    ! With a 2-norm stopping criterion the residual norm is reduced together
    ! with the Gram data (column 2*s+2 of temp_fa), one global reduction per
    ! block instead of two. The test is then done after the next MPK, on the
    ! same residual and with the same iteration count. On exit that MPK is
    ! wasted, X and R are not changed by it.
    fused_residual_norm = psb_conv_uses_rn2(stopdat)
    ! To avoid most of the wasted MPK, the residual norm of the next block is
    ! predicted from the last two (geometric decrease). When the prediction
    ! is close to the target, or at ITMAX, the residual is tested before the
    ! MPK with an explicit norm (one more global reduction, in those blocks
    ! only), and the fused test is skipped in that block.
    residual_norm_last   = -sone
    residual_norm_previous   = -sone
    residual_norm_target = szero
    if(fused_residual_norm) residual_norm_target = psb_conv_target_rn2(stopdat)

    ! Fused device kernels for the Gram data and the updates (CUDA vectors
    ! only, s <= 16, each call falls back to the generic path when it cannot
    ! be used). PSB_SSTEP_FUSED=0 disables them.
    ! With the fused residual norm, x = x + P*alpha is deferred to the update
    ! of P and V, where P is read anyway (x_update_pending, applied there or on exit
    ! from the loop, P and alpha being unchanged in between).
    use_fused_kernels = .false.
    x_update_pending = .false.
#if defined(PSB_HAVE_CUDA)
    use_fused_kernels = .true.
    call get_environment_variable('PSB_SSTEP_FUSED', env_value, env_length, env_status)
    if((env_status == 0) .and. (env_length > 0)) use_fused_kernels = (env_value(1:1) /= '0')
#endif
    allocate(alpha(s), beta(s, s), W(s, s), pW(s), temp_fa(s, 2*s + 2), B2(s, s), c0(s), aux_fa(4*n_col), stat = info)
    temp_fa = czero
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
      if(Gram_solver_ == lapackLU) call cgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call cpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call cgetrs('N', s, 1, W, s, pW, alpha, s, info)
        case(lapackCC);   call cpotrs('L', s, 1, W, s, alpha, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update solution and residual
      if(doTiming) call psb_tic(timer_idx_axpby)
      done_on_device = .false.
#if defined(PSB_HAVE_CUDA)
      if(use_fused_kernels .and. fused_residual_norm) then
        done_on_device    = psb_c_cuda_sstep_r(V, alpha, r, s, desc_a)
        x_update_pending = done_on_device
      else if(use_fused_kernels) then
        done_on_device = psb_c_cuda_sstep_xr(P, V, alpha, x, r, s, desc_a)
      end if
#endif
      if(.not. done_on_device) then
        call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)
        call psb_geaxpby(V, -alpha, r, desc_a, info, upd_flag = .true.)
      end if
      if(doTiming) call psb_toc(timer_idx_axpby)

      ! Check convergence (here only without the fused residual norm)
      if(.not. fused_residual_norm) then
        if(psb_check_conv(methdfullname, itidx, x, r, desc_a, stopdat, info)) exit
      end if

      ! Early test with the fused residual norm, see above
      early_test_done = .false.
      if(fused_residual_norm) then
        residual_norm_predicted = huge(sone)
        if((residual_norm_last > szero) .and. (residual_norm_previous > szero)) &
             & residual_norm_predicted = residual_norm_last * (residual_norm_last / residual_norm_previous)
        if((residual_norm_predicted <= early_test_factor * residual_norm_target) .or. (itidx >= itmax_)) then
          early_test_done = .true.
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
      done_on_device = .false.
#if defined(PSB_HAVE_CUDA)
      ! One pass over [P Z r]^H [Q r], r . r included
      if(use_fused_kernels) done_on_device = psb_c_cuda_sstep_gram(P, Z, r, Q, s, desc_a, temp_fa)
#endif
      if(.not. done_on_device) then
        call psb_gedots(P, Q, temp_fa(:, 1 : s), desc_a, info, global = .false.)
        call psb_gedots(Z, Q, temp_fa(:, s+1 : 2*s), desc_a, info, global = .false.)
        call psb_gedots(Z, r, temp_fa(:, 2*s + 1), desc_a, info, global = .false.)
        if(fused_residual_norm) temp_fa(1, 2*s + 2) = psb_genrm2(r, desc_a, info, global = .false.)**2
      end if
      if(doTiming) call psb_toc(timer_idx_dotloc)
      if(doTiming) call psb_tic(timer_idx_dotred)
      call psb_sum(desc_a%get_context(), temp_fa)
      if(doTiming) call psb_toc(timer_idx_dotred)

      ! Check convergence on the residual norm reduced with the Gram data
      if(fused_residual_norm) then
        residual_norm_previous = residual_norm_last
        residual_norm_last = sqrt(max(real(temp_fa(1, 2*s + 2), psb_spk_), szero))
        if(.not. early_test_done) then
          if(psb_check_conv_rn2(methdfullname, itidx, residual_norm_last, desc_a, stopdat, info)) exit
        end if
      end if

      !Compute new rhs for beta
      B2 = -temp_fa(:, 1 : s)

      ! Solve for beta
      beta = B2
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_2D(W, beta, FGS_sweeps_)
        case(lapackLU);   call cgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call cpotrs('L', s, s, W, s, beta, s, info)
        case default
          info = psb_err_invalid_input_ 
          return
      end select
      if(doTiming) call psb_toc(timer_idx_gramsolve)

      ! Update P and V. Use of temp_mv in needed because internal dgemm constraint
      if(doTiming) call psb_tic(timer_idx_axpby)
      done_on_device = .false.
#if defined(PSB_HAVE_CUDA)
      if(use_fused_kernels .and. x_update_pending) then
        done_on_device = psb_c_cuda_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, desc_a)
        if(done_on_device) x_update_pending = .false.
      else if(use_fused_kernels) then
        done_on_device = psb_c_cuda_sstep_upd2(P, Z, V, Q, beta, s, desc_a)
      end if
#endif
      if(.not. done_on_device) then
        if(x_update_pending) then
          call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)
          x_update_pending = .false.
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
      ! W = Z^H Q - beta^H B2, conjugate transpose for the complex types
      call cgemm('C', 'N', s, s, s, -cone, beta, s, B2, s, cone, W, s)
      if(doTiming) call psb_toc(timer_idx_GEMM)
      
      !Compute new rhs for alpha
      alpha = temp_fa(:, 2*s + 1)
    end do
    ! Deferred x update of the last block (exit after the residual update)
    if(x_update_pending) call psb_geaxpby(P, alpha, x, desc_a, info, upd_flag = .true.)

    deallocate(alpha, beta, W, pW, temp_fa, aux_fa, B2, c0, stat = info)
  end subroutine

  function psb_c_chebyshev_coefficients(a, prec, desc, info, eigext) result(coeff)
    use psb_eigsolve_mod
    type(psb_cspmat_type), intent(in)     :: a
    class(psb_cprec_type), intent(inout)  :: prec
    type(psb_desc_type), intent(in)       :: desc
    integer(psb_ipk_), intent(out)        :: info
    complex(psb_spk_), optional, intent(in)  :: eigext(2)
    
    complex(psb_spk_) :: lambda_max, lambda_min
    complex(psb_spk_) :: coeff(3)

    info = psb_success_

    if(present(eigext)) then
      lambda_min = eigext(1)
      lambda_max = eigext(2)
    else 
      call psb_powermethod(a, prec, lambda_max, desc, info)
      ! A is Hermitian, the imaginary part of the Rayleigh quotient is only rounding
      lambda_max = cmplx(real(lambda_max), szero, psb_spk_)
      lambda_min = czero
    end if

    if(info /= psb_success_) then 
      info = psb_err_from_subroutine_
      return
    end if

    if((aimag(lambda_min) /= szero) .or. (aimag(lambda_max) /= szero)) then
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    if((real(lambda_min) < 0) .or. (real(lambda_max) < real(lambda_min))) then 
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    coeff(1) = 2_psb_spk_ / (lambda_max - lambda_min)
    coeff(2) = (lambda_max + lambda_min) / (lambda_max - lambda_min)
    coeff(3) = cone
  end function psb_c_chebyshev_coefficients

  subroutine inner_solver_fgs_1D(M, rhs, num_iter)
    complex(psb_spk_), intent(in)    :: M(:, :)
    complex(psb_spk_), intent(inout) :: rhs(:)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    complex(psb_spk_)    :: sol(size(rhs))

    sol = czero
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
    complex(psb_spk_), intent(in)    :: M(:, :)
    complex(psb_spk_), intent(inout) :: rhs(:, :)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    complex(psb_spk_)    :: sol(size(rhs, 1), size(rhs, 2))

    sol = czero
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
end subroutine psb_cscg_vect