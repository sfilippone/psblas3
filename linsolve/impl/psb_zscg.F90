subroutine psb_zscg_vect(a, prec, b, x, s, eps, desc_a, info, &
                      & itmax, iter, err, itrace, istop, &
                      & base_type, eigext, Gram_solver, FGS_sweeps, alg_version)
  use psb_base_mod
  use psb_prec_mod
  use psb_z_linsolve_conv_mod
  use psb_linsolve_mod
  use psb_pMPK_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod
#endif

  implicit none
  type(psb_zspmat_type), intent(in)     :: a
  class(psb_zprec_type), intent(inout)  :: prec
  type(psb_z_vect_type), intent(inout)  :: b, x
  integer(psb_ipk_), intent(in)         :: s
  real(psb_dpk_), intent(in)            :: eps
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
  integer(psb_ipk_), optional, intent(out)  :: iter
  real(psb_dpk_), optional, intent(out)     :: err
  character, optional, intent(in)           :: base_type
  complex(psb_dpk_), optional, intent(in)      :: eigext(2)
  character(len=3), optional, intent(in)    :: Gram_solver
  integer(psb_ipk_), optional, intent(in)   :: FGS_sweeps
  integer(psb_ipk_), optional, intent(in)   :: alg_version
  
  ! Local vars
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: istop_, itmax_, itrace_, FGS_sweeps_, alg_version_
  character(len=3)    :: base_type_, Gram_solver_
  integer(psb_ipk_)   :: err_act, np, me, debug_level, debug_unit, n_col, n_row
  integer(psb_lpk_)   :: mglob
  character(len=20)           :: name = 'psb_zscg'
  character(len=*), parameter :: methdbasename = 'sStepCG'
  character(len=20)           :: methdfullname

  type(psb_z_vect_type)           :: r  
  type(psb_z_multivect_type)      :: Z, Q, P, V, temp_mv
  complex(psb_dpk_)                  :: cheb_coeff(3)
  integer(psb_ipk_)               :: itidx
  
  type(psb_itconv_type)         :: stopdat
  real(psb_dpk_)                :: derr

  type(psb_z_multivect_type), target  :: aux_mv
  complex(psb_dpk_), allocatable, target :: aux_fa(:)

  character(len=3), parameter   :: forwardGS = "FGS"
  character(len=3), parameter   :: lapackLU = "LLU"
  character(len=3), parameter   :: lapackCC = "LCC"

  integer(psb_ipk_), parameter  :: algV1 = 1
  integer(psb_ipk_), parameter  :: algV2 = 2

  class(psb_z_base_multivect_type), pointer :: mvect_mold
  class(psb_z_base_vect_type), pointer      :: vect_mold
  type(psb_z_base_multivect_type), target   :: mvect_base
  type(psb_z_base_vect_type), target        :: vect_base
#if defined(PSB_HAVE_CUDA)
  type(psb_z_multivect_cuda), target        :: mvect_cuda
  type(psb_z_vect_cuda), target             :: vect_cuda
#endif
  
  ! Per-phase timers, printed at the end of the solve. The MPK may adds 'chebyshev', 'spmv' and 'precapply'.
  logical, parameter :: doTiming = .false.
  integer(psb_ipk_), save :: timer_session_depth
  integer(psb_ipk_), save :: timer_idx_axpby, timer_idx_mpk, timer_idx_dotloc, timer_idx_dotred, &
                            & timer_idx_GEMM, timer_idx_gramfact, timer_idx_gramsolve

  info = psb_success_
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
    type is(psb_z_vect_cuda)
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
  
  !Allocate and assembly data structure
  ! Work space built with scratch, as in CG, so with the device molds it is
  ! allocated on the device with no host fill, halo exchange or copy. It is
  ! zeroed here, as geall did before
  if(info == psb_success_) call psb_geasb(r, desc_a, info, mold = vect_mold, scratch = .true.)
  if(info == psb_success_) call psb_geasb(Z, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(Q, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(P, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(V, desc_a, info, mold = mvect_mold, scratch = .true., n = s)
  if(info == psb_success_) call psb_geasb(aux_mv, desc_a, info, mold = mvect_mold, scratch = .true., n = 3_psb_ipk_)
  if(info == psb_success_) then
    call r%zero()
    call Z%zero()
    call Q%zero()
    call P%zero()
    call V%zero()
    call aux_mv%zero()
  end if

  if(info /= psb_success_) then 
    info = psb_err_from_subroutine_ 
    call psb_errpush(info, name)
    goto 9999
  end if

  ! First residual calculation
  call psb_geaxpby(zone, b, zzero, r, desc_a, info)
  if(info == psb_success_) call psb_spmm(-zone, a, x, zone, r, desc_a, info)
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
      cheb_coeff = zzero
    case("C")
      cheb_coeff = psb_z_chebyshev_coefficients(a, prec, desc_a, info, eigext)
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

  if(info == psb_success_) call psb_gefree(r, desc_a, info)
  if(info == psb_success_) call psb_gefree(Z, desc_a, info)
  if(info == psb_success_) call psb_gefree(Q, desc_a, info)
  if(info == psb_success_) call psb_gefree(P, desc_a, info)
  if(info == psb_success_) call psb_gefree(V, desc_a, info)
  if(info == psb_success_) call psb_gefree(aux_mv, desc_a, info)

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

9999 call psb_error_handler(err_act)
  return

contains 
  subroutine inner_dscg_v1()
    complex(psb_dpk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :)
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
      if(Gram_solver_ == lapackLU) call zgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call zpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call zgetrs('N', s, ione, W, s, pW, alpha, s, info)
        case(lapackCC);   call zpotrs('L', s, ione, W, s, alpha, s, info)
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
        case(lapackLU);   call zgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call zpotrs('L', s, s, W, s, beta, s, info)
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
    complex(psb_dpk_), allocatable     :: alpha(:), beta(:, :), W(:, :), temp_fa(:, :), B2(:, :), c0(:)
    integer(psb_ipk_), allocatable  :: pW(:)
  
    allocate(alpha(s), beta(s, s), W(s, s), pW(s), temp_fa(s, 2*s + 1), B2(s, s), c0(s), aux_fa(4*n_col), stat = info)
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
      if(Gram_solver_ == lapackLU) call zgetrf(s, s, W, s, pW, info)
      if(Gram_solver_ == lapackCC) call zpotrf('L', s, W, s, info)
      if(doTiming) call psb_toc(timer_idx_gramfact)

      ! Solve for alpha
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_1D(W, alpha, FGS_sweeps_)
        case(lapackLU);   call zgetrs('N', s, ione, W, s, pW, alpha, s, info)
        case(lapackCC);   call zpotrs('L', s, ione, W, s, alpha, s, info)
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

      ! Check convergence
      if(psb_check_conv(methdfullname, itidx, x, r, desc_a, stopdat, info)) exit

      ! Matrix power kernel
      if(doTiming) call psb_tic(timer_idx_mpk)
      call psb_pMPK(a, prec, r, Z, Q, s, desc_a, info, base_type = base_type_, &
                    & alpha = cheb_coeff(1), beta = cheb_coeff(2), gamma = cheb_coeff(3), &
                    & mvec_temp = aux_mv, farr_temp = aux_fa)
      if(doTiming) call psb_toc(timer_idx_mpk)

      ! Compute dot products
      if(doTiming) call psb_tic(timer_idx_dotloc)
      call psb_gedots(P, Q, temp_fa(:, 1 : s), desc_a, info, global = .false.)
      call psb_gedots(Z, Q, temp_fa(:, s+1 : 2*s), desc_a, info, global = .false.)
      call psb_gedots(Z, r, temp_fa(:, 2*s + 1), desc_a, info, global = .false.)
      if(doTiming) call psb_toc(timer_idx_dotloc)
      if(doTiming) call psb_tic(timer_idx_dotred)
      call psb_sum(desc_a%get_context(), temp_fa)
      if(doTiming) call psb_toc(timer_idx_dotred)

      !Compute new rhs for beta
      B2 = -temp_fa(:, 1 : s)

      ! Solve for beta
      beta = B2
      if(doTiming) call psb_tic(timer_idx_gramsolve)
      select case(Gram_solver_)
        case(forwardGS);  call inner_solver_fgs_2D(W, beta, FGS_sweeps_)
        case(lapackLU);   call zgetrs('N', s, s, W, s, pW, beta, s, info)
        case(lapackCC);   call zpotrs('L', s, s, W, s, beta, s, info)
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
      
      !Compute new Gram matrix
      W = temp_fa(:, s+1 : 2*s)
      if(doTiming) call psb_tic(timer_idx_GEMM)
      ! W = W - beta^H B2, conjugate transpose for the complex types
      call zgemm('C', 'N', s, s, s, -zone, beta, s, B2, s, zone, W, s)
      if(doTiming) call psb_toc(timer_idx_GEMM)
      
      !Compute new rhs for alpha
      alpha = temp_fa(:, 2*s + 1)
    end do

    deallocate(alpha, beta, W, pW, temp_fa, aux_fa, B2, c0, stat = info)
  end subroutine

  function psb_z_chebyshev_coefficients(a, prec, desc, info, eigext) result(coeff)
    use psb_eigsolve_mod
    type(psb_zspmat_type), intent(in)     :: a
    class(psb_zprec_type), intent(inout)  :: prec
    type(psb_desc_type), intent(in)       :: desc
    integer(psb_ipk_), intent(out)        :: info
    complex(psb_dpk_), optional, intent(in)  :: eigext(2)
    
    complex(psb_dpk_) :: lambda_max, lambda_min
    complex(psb_dpk_) :: coeff(3)

    info = psb_success_

    if(present(eigext)) then
      lambda_min = eigext(1)
      lambda_max = eigext(2)
    else 
      call psb_powermethod(a, prec, lambda_max, desc, info)
      ! A is Hermitian, the imaginary part of the Rayleigh quotient is only rounding
      lambda_max = cmplx(real(lambda_max), dzero, psb_dpk_)
      lambda_min = zzero
    end if

    if(info /= psb_success_) then 
      info = psb_err_from_subroutine_
      return
    end if

    if((aimag(lambda_min) /= dzero) .or. (aimag(lambda_max) /= dzero)) then
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    if((real(lambda_min) < 0) .or. (real(lambda_max) < real(lambda_min))) then 
      info = psb_err_fatal_ ! TODO: set the correct error
      return
    end if

    coeff(1) = 2_psb_dpk_ / (lambda_max - lambda_min)
    coeff(2) = (lambda_max + lambda_min) / (lambda_max - lambda_min)
    coeff(3) = zone
  end function psb_z_chebyshev_coefficients

  subroutine inner_solver_fgs_1D(M, rhs, num_iter)
    complex(psb_dpk_), intent(in)    :: M(:, :)
    complex(psb_dpk_), intent(inout) :: rhs(:)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    complex(psb_dpk_)    :: sol(size(rhs))

    sol = zzero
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
    complex(psb_dpk_), intent(in)    :: M(:, :)
    complex(psb_dpk_), intent(inout) :: rhs(:, :)
    integer(psb_ipk_), intent(in) :: num_iter

    integer(psb_ipk_) :: iter_idx, i, j, n
    complex(psb_dpk_)    :: sol(size(rhs, 1), size(rhs, 2))

    sol = zzero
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
end subroutine psb_zscg_vect