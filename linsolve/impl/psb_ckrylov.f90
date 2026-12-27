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
!
! File: psb_krylov_mod.f90
!  Interfaces for Krylov subspace iterative methods.
!
!
! Subroutine: psb_ckrylov
! 
!    Front-end for the Krylov subspace iterations, complexversion
!    
! Arguments:
!
!    methd  -  character                    The specific method; can take the values:
!                                           CG
!                                           FCG
!                                           CGS
!                                           BICG
!                                           BICGSTAB
!                                           BICGSTABL
!                                           RGMRES
!                                           
!    a      -  type(psb_cspmat_type)      Input: sparse matrix containing A.
!    prec   -  class(psb_cprec_type)       Input: preconditioner
!    b      -  complex,dimension(:)         Input: vector containing the
!                                           right hand side B
!    x      -  complex,dimension(:)         Input/Output: vector containing the
!                                           initial guess and final solution X.
!    eps    -  real                         Input: Stopping tolerance; the iteration is
!                                           stopped when the error
!                                           estimate |err| <= eps
!                                           
!    desc_a -  type(psb_desc_type).       Input: The communication descriptor.
!    info   -  integer.                     Output: Return code
!
!    itmax  -  integer(optional)            Input: maximum number of iterations to be
!                                           performed.
!    iter   -  integer(optional)            Output: how many iterations have been
!                                           performed.
!    err    -  real   (optional)            Output: error estimate on exit
!    itrace -  integer(optional)            Input: print an informational message
!                                           with the error estimate every itrace
!                                           iterations
!    irst   -  integer(optional)            Input: restart parameter for RGMRES and 
!                                           BICGSTAB(L) methods
!    istop  -  integer(optional)            Input: stopping criterion, or how
!                                           to estimate the error. 
!                                           1: err =  |r|/(|a||x|+|b|)
!                                           2: err =  |r|/|b|
!                                           where r is the (preconditioned, recursive
!                                           estimate of) residual 
! 
subroutine psb_ckrylov_vect(method, a, prec, b, x, eps, desc_a, info, &
                        & itmax, iter, err, itrace, irst, istop, cond, s1, s2, wrk, &
                        & steps, base_type, eigext, Gram_solver, FGS_sweeps, alg_version, &
                        & trans)

  use psb_base_mod
  use psb_prec_mod, only : psb_cprec_type
  use psb_linsolve_mod, psb_protect_name => psb_ckrylov_vect

  character(len=*)                     :: method
  type(psb_cspmat_type), intent(in)    :: a
  type(psb_desc_type), intent(in)      :: desc_a
  class(psb_cprec_type), intent(inout) :: prec 
  type(psb_c_vect_type), intent(inout) :: b
  type(psb_c_vect_type), intent(inout) :: x
  real(psb_spk_), intent(in)           :: eps
  integer(psb_ipk_), intent(out)       :: info
  integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, irst, istop, steps
  integer(psb_ipk_), optional, intent(out)  :: iter
  real(psb_spk_), optional, intent(out)     :: err, cond
  character, optional, intent(in)           :: base_type
  complex(psb_spk_), optional, intent(in)      :: eigext(2)
  character(len=3), optional, intent(in)    :: Gram_solver
  integer(psb_ipk_), optional, intent(in)   :: FGS_sweeps
  integer(psb_ipk_), optional, intent(in)   :: alg_version
  type(psb_c_vect_type), intent(inout), optional         :: s1, s2
  character(len=1), optional, intent(in)    :: trans
  ! Optional persistent workspace, currently used by FCG only (see psb_cfcg).
  ! TODO: extend WRK to all the Krylov methods (CG, BICG, CGS, BICGSTAB,
  ! BICGSTAB(L), RGMRES, GCR, MINRES, ...), not only FCG, so that any method
  ! used e.g. as a coarse-level solver can reuse its vectors across calls.
  type(psb_c_vect_type), intent(inout), optional, target :: wrk(:)

  abstract interface
    subroutine psb_ckryl_vect(a, prec, b, x, eps, desc_a, info, &
                          & itmax, iter, err, itrace, istop, s1, s2, trans)
      import :: psb_ipk_, psb_spk_, psb_desc_type, &
           & psb_cspmat_type, psb_cprec_type, psb_c_vect_type
      type(psb_cspmat_type), intent(in)    :: a
      type(psb_desc_type), intent(in)      :: desc_a
      type(psb_c_vect_type), intent(inout) :: b
      type(psb_c_vect_type), intent(inout) :: x
      real(psb_spk_), intent(in)           :: eps
      class(psb_cprec_type), intent(inout) :: prec
      integer(psb_ipk_), intent(out)           :: info
      integer(psb_ipk_), optional, intent(in)  :: itmax, itrace, istop
      integer(psb_ipk_), optional, intent(out) :: iter
      real(psb_spk_), optional, intent(out)    :: err
      type(psb_c_vect_type), intent(inout), optional  :: s1, s2
      character(len=1), optional, intent(in) :: trans
    end subroutine psb_ckryl_vect

    subroutine psb_ckryl_rest_vect(a, prec, b, x, eps, desc_a, info, &
                                & itmax, iter, err, itrace, irst, istop, s1, s2, trans)
      import :: psb_ipk_, psb_spk_, psb_desc_type, &
           & psb_cspmat_type, psb_cprec_type, psb_c_vect_type
      type(psb_cspmat_type), intent(in)    :: a
      type(psb_desc_type), intent(in)      :: desc_a
      class(psb_cprec_type), intent(inout) :: prec
      type(psb_c_vect_type), intent(inout) :: b
      type(psb_c_vect_type), intent(inout) :: x
      real(psb_spk_), intent(in)           :: eps
      integer(psb_ipk_), intent(out)            :: info
      integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, irst, istop
      integer(psb_ipk_), optional, intent(out)  :: iter
      real(psb_spk_), optional, intent(out)     :: err
      type(psb_c_vect_type), intent(inout), optional  :: s1, s2
      character(len=1), optional, intent(in) :: trans
    end subroutine psb_ckryl_rest_vect

    subroutine psb_ckryl_cond_vect(a, prec, b, x, eps, desc_a, info, &
         & itmax, iter, err, itrace, istop, cond, s1, s2)
      import :: psb_ipk_, psb_spk_, psb_desc_type, &
           & psb_cspmat_type, psb_cprec_type, psb_c_vect_type
      type(psb_cspmat_type), intent(in)    :: a
      type(psb_desc_type), intent(in)      :: desc_a
      class(psb_cprec_type), intent(inout) :: prec
      type(psb_c_vect_type), intent(inout) :: b
      type(psb_c_vect_type), intent(inout) :: x
      real(psb_spk_), intent(in)           :: eps
      integer(psb_ipk_), intent(out)            :: info
      integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
      integer(psb_ipk_), optional, intent(out)  :: iter
      real(psb_spk_), optional, intent(out)     :: err, cond
      type(psb_c_vect_type), intent(inout), optional  :: s1, s2
    end subroutine psb_ckryl_cond_vect
    
    subroutine psb_ckryl_cond_wrk_vect(a, prec, b, x, eps, desc_a, info, &
         & itmax, iter, err, itrace, istop, cond, s1, s2, wrk)
      import :: psb_ipk_, psb_spk_, psb_desc_type, &
           & psb_cspmat_type, psb_cprec_type, psb_c_vect_type
      type(psb_cspmat_type), intent(in)    :: a
      type(psb_desc_type), intent(in)      :: desc_a
      class(psb_cprec_type), intent(inout) :: prec
      type(psb_c_vect_type), intent(inout) :: b
      type(psb_c_vect_type), intent(inout) :: x
      real(psb_spk_), intent(in)           :: eps
      integer(psb_ipk_), intent(out)            :: info
      integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
      integer(psb_ipk_), optional, intent(out)  :: iter
      real(psb_spk_), optional, intent(out)     :: err, cond
      type(psb_c_vect_type), intent(inout), optional          :: s1, s2
      type(psb_c_vect_type), intent(inout), optional, target  :: wrk(:)
    end subroutine psb_ckryl_cond_wrk_vect

    subroutine psb_ckryl_step_vect(a, prec, b, x, s, eps, desc_a, info, &
                                & itmax, iter, err, itrace, istop, &
                                & base_type, eigext, Gram_solver, FGS_sweeps, alg_version)
      import :: psb_ipk_, psb_spk_, psb_desc_type, &
           & psb_cspmat_type, psb_cprec_type, psb_c_vect_type
      type(psb_cspmat_type), intent(in)    :: a
      class(psb_cprec_type), intent(inout) :: prec
      type(psb_c_vect_type), intent(inout) :: b
      type(psb_c_vect_type), intent(inout) :: x
      integer(psb_ipk_), intent(in)        :: s
      real(psb_spk_), intent(in)           :: eps
      type(psb_desc_type), intent(in)      :: desc_a
      integer(psb_ipk_), intent(out)            :: info
      integer(psb_ipk_), optional, intent(in)   :: itmax, itrace, istop
      integer(psb_ipk_), optional, intent(out)  :: iter
      real(psb_spk_), optional, intent(out)     :: err
      character, optional, intent(in)           :: base_type
      complex(psb_spk_), optional, intent(in)      :: eigext(2)
      character(len=3), optional, intent(in)    :: Gram_solver
      integer(psb_ipk_), optional, intent(in)   :: FGS_sweeps
      integer(psb_ipk_), optional, intent(in)   :: alg_version
    end subroutine psb_ckryl_step_vect
  end interface

  procedure(psb_ckryl_vect)           :: psb_cbicg_vect, psb_ccgstab_vect, psb_ccgs_vect
  procedure(psb_ckryl_rest_vect)      :: psb_crgmres_vect, &
                                          & psb_ccgstabl_vect, psb_cgcr_vect
  procedure(psb_ckryl_cond_vect)      :: psb_ccg_vect, psb_cminres_vect
  procedure(psb_ckryl_cond_wrk_vect)  :: psb_cfcg_vect
  procedure(psb_ckryl_step_vect)      :: psb_cscg_vect

  logical             :: do_alloc_wrk
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: me, np, err_act, itrace_, steps_, alg_version_
  character(len=20)   :: name
  character(len=len(method)) :: method_
  character(len=1) :: trans_

  info = psb_success_
  name = 'psb_krylov'
  call psb_erractionsave(err_act)

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)

  ! Default return for COND
  if(present(cond)) cond = szero

  itrace_ = -1
  if(present(itrace)) itrace_ = itrace

  method_ = psb_toupper(method)
  trans_ = 'N'
  select case (method_)
  case ('CG', 'FCG', 'SSTEPCG', 'MINRES', 'PMINRES')
    ! These methods use the original operator.
  case default
    if (present(trans)) trans_ = psb_toupper(trans)
    if (trans_ /= 'N' .and. trans_ /= 'T' .and. trans_ /= 'C') then
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err=trans_)
      goto 9999
    end if
  end select

  do_alloc_wrk = .not. prec%is_allocated_wrk()
  if(do_alloc_wrk) call prec%allocate_wrk(info, vmold=x%v, desc=desc_a)

  select case(method_)
    case('CG') 
      call psb_ccg_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, cond = cond, s1 = s1, s2 = s2)
    case('FCG') 
      call psb_cfcg_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, cond = cond, s1 = s1, s2 = s2, wrk = wrk)
    case('GCR') 
      call psb_cgcr_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, irst = irst, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('CGS') 
      call psb_ccgs_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('BICG') 
      call psb_cbicg_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('BICGSTAB') 
      call psb_ccgstab_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('RGMRES', 'GMRES')
      call psb_crgmres_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, irst = irst, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('MINRES', 'PMINRES')
      call psb_cminres_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, cond = cond, s1 = s1, s2 = s2)
    case('BICGSTABL')
      call psb_ccgstabl_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, irst = irst, istop = istop, s1 = s1, s2 = s2, trans = trans_)
    case('SSTEPCG')
      ! steps (default = 5)
      steps_ = 5
      if(present(steps)) steps_ = steps

      ! Algorithm version (default = 2)
      alg_version_ = 2
      if(present(alg_version)) alg_version_ = alg_version
      
      call psb_cscg_vect(a, prec, b, x, steps_, eps, desc_a, info, &
          & itmax = itmax, iter = iter, err = err, itrace = itrace_, istop = istop, &
          & base_type = base_type, eigext = eigext, Gram_solver = Gram_solver, &
          & FGS_sweeps = FGS_sweeps, alg_version = alg_version_)
      
    case default
      if(me == psb_root_) write(psb_err_unit, *) trim(name) , &
          & ': Warning: Unknown method  ', method, ', defaulting to BiCGSTAB'
      
      call psb_ccgstab_vect(a, prec, b, x, eps, desc_a, info, &
          & itmax, iter, err, itrace = itrace_, istop = istop, s1 = s1, s2 = s2, trans = trans_)
  end select

  if((info == psb_success_) .and. do_alloc_wrk) call prec%free_wrk(info)
  
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = trim(method))
    goto 9999
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_ckrylov_vect

! Subroutine: psb_ckrylov
!
!    Front-end for block Krylov subspace iterations, complex version
!
! Arguments:
!
!    method -  character                   CG, DP-BCG, GMRES or RGMRES
!
!    a      -  type(psb_cspmat_type)      Input: sparse matrix containing A.
!    prec   -  class(psb_cprec_type)       Input: preconditioner
!    b      -  type(psb_c_multivect_type)  Input: multivector containing the
!                                           right hand side B
!    x      -  type(psb_c_multivect_type)  Input/Output: multivector containing the
!                                           initial guess and final solution X.
!    eps    -  real                         Input: Stopping tolerance; the iteration is
!                                           stopped when the error
!                                           estimate |err| <= eps
!
!    desc_a -  type(psb_desc_type).       Input: The communication descriptor.
!    info   -  integer.                     Output: Return code
!
!    itmax  -  integer(optional)            Input: maximum number of block steps
!    iter   -  integer(optional)            Output: total block steps performed
!    err    -  real   (optional)            Output: largest column error on exit
!    itrace -  integer(optional)            Input: print an informational message
!                                           with the error estimate every itrace
!                                           iterations
!    istop  -  integer(optional)            Input: stopping criterion per column
!                                           1: infinity-norm backward error
!                                           2: relative residual 2-norm
!                                           3: absolute residual 2-norm
!    trans  -  character(optional)          Input: N, T or C for A and the GMRES preconditioner
!    irst   -  integer(optional)            Input: block steps per GMRES restart (default 10)
!
subroutine psb_ckrylov_mvect(method, a, prec, b, x, eps, desc_a, info, &
                             & itmax, iter, err, itrace, istop, trans, irst)
  use psb_base_mod
  use psb_prec_mod, only : psb_cprec_type
  use psb_linsolve_mod, psb_protect_name => psb_ckrylov_mvect
  implicit none
  character(len=*)                           :: method
  type(psb_cspmat_type), intent(in)         :: a
  class(psb_cprec_type), intent(inout)      :: prec
  type(psb_c_multivect_type), intent(inout) :: b, x
  real(psb_spk_), intent(in)                  :: eps
  type(psb_desc_type), intent(in)            :: desc_a
  integer(psb_ipk_), intent(out)             :: info
  integer(psb_ipk_), optional, intent(in)    :: itmax, itrace, istop, irst
  integer(psb_ipk_), optional, intent(out)   :: iter
  real(psb_spk_), optional, intent(out)       :: err
  character(len=1), optional, intent(in)     :: trans

  interface
    subroutine psb_cbcg_mvect(a, prec, b, x, eps, desc_a, info, &
                              & itmax, iter, err, itrace, istop)
      import :: psb_ipk_, psb_spk_, psb_desc_type, psb_cspmat_type, &
              & psb_cprec_type, psb_c_multivect_type
      type(psb_cspmat_type), intent(in)         :: a
      class(psb_cprec_type), intent(inout)      :: prec
      type(psb_c_multivect_type), intent(inout) :: b, x
      real(psb_spk_), intent(in)                  :: eps
      type(psb_desc_type), intent(in)            :: desc_a
      integer(psb_ipk_), intent(out)             :: info
      integer(psb_ipk_), optional, intent(in)    :: itmax, itrace, istop
      integer(psb_ipk_), optional, intent(out)   :: iter
      real(psb_spk_), optional, intent(out)       :: err
    end subroutine psb_cbcg_mvect

    subroutine psb_cbrgmres_mvect(a, prec, b, x, eps, desc_a, info, &
                                  & itmax, iter, err, itrace, irst, istop, trans)
      import :: psb_ipk_, psb_spk_, psb_desc_type, psb_cspmat_type, &
              & psb_cprec_type, psb_c_multivect_type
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
    end subroutine psb_cbrgmres_mvect
  end interface

  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: err_act, itrace_
  character(len=20)   :: name
  character(len=1)    :: trans_

  name = 'psb_ckrylov_mvect'
  info = psb_success_
  call psb_erractionsave(err_act)
  ctxt = desc_a%get_context()
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

  itrace_ = -1
  if(present(itrace)) itrace_ = itrace

  select case(psb_toupper(method))
    case('CG', 'DP-BCG')
      ! Symmetric/Hermitian solvers ignore TRANS.
      call psb_cbcg_mvect(a, prec, b, x, eps, desc_a, info, &
                          & itmax, iter, err, itrace_, istop)
    case('RGMRES', 'GMRES')
      trans_ = 'N'
      if(present(trans)) trans_ = psb_toupper(trans)
      if(trans_ /= 'N' .and. trans_ /= 'T' .and. trans_ /= 'C') then
        info = psb_err_invalid_input_
        call psb_errpush(info, name, a_err = trans_)
        goto 9999
      end if
      call psb_cbrgmres_mvect(a, prec, b, x, eps, desc_a, info, &
                              & itmax, iter, err, itrace_, irst, istop, trans_)
    case default
      info = psb_err_invalid_input_
      call psb_errpush(info, name, a_err = trim(method))
      goto 9999
  end select
  if(info /= psb_success_) then
    call psb_errpush(psb_err_from_subroutine_, name, a_err = trim(method))
    goto 9999
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_ckrylov_mvect
