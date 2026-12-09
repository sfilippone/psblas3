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
! File: psb_base_linsolve_mod.f90
!  Interfaces for linear solvers' convergence handling.
!
Module psb_base_linsolve_conv_mod

  use psb_const_mod

  interface psb_end_conv
    module procedure psb_d_end_conv
  end interface

  interface psb_check_conv_rn2
    module procedure psb_s_check_conv_rn2, psb_d_check_conv_rn2
  end interface

  !
  integer(psb_ipk_), parameter :: psb_istop_min_     = 1
  integer(psb_ipk_), parameter :: psb_istop_ani_     = 1
  integer(psb_ipk_), parameter :: psb_istop_bn2_     = 2
  integer(psb_ipk_), parameter :: psb_istop_rn2_abs_ = 3
  integer(psb_ipk_), parameter :: psb_istop_rrn2_    = 4
  integer(psb_ipk_), parameter :: psb_istop_scbn2_   = 5
  integer(psb_ipk_), parameter :: psb_istop_max_     = 3
  
  ! Fields in controls and values
  integer(psb_ipk_), parameter :: psb_ik_bni_=1, psb_ik_rni_=2, psb_ik_ani_=3
  integer(psb_ipk_), parameter :: psb_ik_xni_=4, psb_ik_bn2_=5, psb_ik_r0n2_=6
  integer(psb_ipk_), parameter :: psb_ik_xn2_=7, psb_ik_errnum_=8, psb_ik_errden_=9
  integer(psb_ipk_), parameter :: psb_ik_eps_=10, psb_ik_rn2_=11, psb_ik_rn2_abs_=12
  integer(psb_ipk_), parameter :: psb_ik_stopc_=1, psb_ik_trace_=2, psb_ik_itmax_=3
  integer(psb_ipk_), parameter :: psb_ik_ivsz_=16
  type psb_itconv_type
    integer(psb_ipk_) :: controls(psb_ik_ivsz_)
    real(psb_dpk_) :: values(psb_ik_ivsz_)
  end type psb_itconv_type

  integer(psb_ipk_), save :: psb_istop_default = psb_istop_bn2_
  
contains

  function psb_is_valid_istop(istop)  result(res)
    integer(psb_ipk_) :: istop
    logical :: res

    res = ((psb_istop_min_<=istop).and.(istop<=psb_istop_max_))
  end function psb_is_valid_istop
  
  function psb_get_istop_default()  result(res)
    integer(psb_ipk_) :: res

    res = psb_istop_default
  end function psb_get_istop_default
  
  subroutine psb_set_istop_default(val) 
    integer(psb_ipk_) :: val
    if ((psb_istop_min_<=val).and.(val<=psb_istop_max_)) &
         & psb_istop_default = val
  end subroutine psb_set_istop_default
  
  subroutine log_header(methdname)
    !use psb_base_mod
    implicit none 
    character(len=*), intent(in)   :: methdname
    character(len=*), parameter    :: fmt='(a18,1x,a4,3(2x,a15))'
    integer(psb_ipk_), parameter             :: outlen=18 
    character(len=len(methdname))  :: mname
    character(len=outlen)          :: outname

    mname = adjustl(trim(methdname))
    write(outname,'(a)') mname(1:min(len_trim(mname),outlen-1))//':'
    write(psb_out_unit,fmt) adjustl(outname),'Iteration','Error Estimate','Tolerance'

  end subroutine log_header


  subroutine log_conv(methdname,me,itx,itrace,errnum,errden,eps)
    !use psb_base_mod
    implicit none 
    character(len=*), intent(in)  :: methdname
    integer(psb_ipk_), intent(in)           :: me, itx, itrace
    real(psb_dpk_), intent(in)    :: errnum, errden, eps
    character(len=*), parameter   :: fmt='(a18,1x,i4,3(2x,es18.9))'
    integer(psb_ipk_), parameter            :: outlen=18 
    character(len=len(methdname)) :: mname
    character(len=outlen)         :: outname

    if ((mod(itx,itrace) == 0).and.(me == 0)) then 
      mname = adjustl(trim(methdname))
      write(outname,'(a)') mname(1:min(len_trim(mname),outlen-1))//':'
      if (errden > dzero ) then 
        write(psb_out_unit,fmt) adjustl(outname),itx,errnum/errden,eps
      else
        write(psb_out_unit,fmt) adjustl(outname),itx,errnum,eps
      end if
    endif

  end subroutine log_conv

  subroutine log_end(methdname,me,it,itrace,errnum,errden,eps,err,iter)
    !use psb_base_mod
    implicit none 
    character(len=*), intent(in) :: methdname
    integer(psb_ipk_), intent(in)          :: me, it,itrace
    real(psb_dpk_), intent(in) :: errnum, errden, eps
    real(psb_dpk_), optional, intent(out) :: err
    integer(psb_ipk_), optional, intent(out)  :: iter

    character(len=*), parameter  :: fmt='(a,2x,es18.9,1x,a,1x,i4,1x,a)'
    character(len=*), parameter  :: fmt1='(a,3(2x,es18.9))'

    if (errden == dzero) then 
      if (errnum > eps) then
        if (itrace >=0) then           
          if (me == 0) then 
            write(psb_out_unit,fmt) trim(methdname)//' failed to converge to ',eps,&
                 & ' in ',it,' iterations. '
            write(psb_out_unit,fmt1) 'Last iteration error estimate: ',&
                 & errnum
          end if
        end if
      end if
      if (present(err)) err=errnum
    else
      if (errnum/errden > eps) then
        if (itrace >=0) then 
          if (me == 0) then 
            write(psb_out_unit,fmt) trim(methdname)//' failed to converge to ',eps,&
                 & ' in ',it,' iterations. '
            write(psb_out_unit,fmt1) 'Last iteration error estimate: ',&
                 & errnum/errden
          end if
        endif
      end if
      if (present(err)) err=errnum/errden
    end if
    if (present(iter)) iter = it

  end subroutine log_end

  
  subroutine psb_d_end_conv(methdname,it,desc_a,stopdat,info,err,iter)
    use psb_base_mod
    implicit none 
    character(len=*), intent(in)    :: methdname
    integer(psb_ipk_), intent(in)             :: it
    type(psb_desc_type), intent(in) :: desc_a
    type(psb_itconv_type)           :: stopdat
    integer(psb_ipk_), intent(out)            :: info
    real(psb_dpk_), optional, intent(out) :: err
    integer(psb_ipk_), optional, intent(out)  :: iter

    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_) :: me, np, err_act, itrace
    real(psb_dpk_)                  :: errnum, errden, eps
    character(len=20)               :: name

    info = psb_success_
    name = 'psb_end_conv'

    ctxt = desc_a%get_context()
    call psb_info(ctxt,me,np)

    errnum = stopdat%values(psb_ik_errnum_) 
    errden = stopdat%values(psb_ik_errden_) 
    eps    = stopdat%values(psb_ik_eps_)
    itrace = stopdat%controls(psb_ik_trace_)
    call log_end(methdname,me,it,itrace,errnum,errden,eps,err,iter)

  end subroutine psb_d_end_conv
  


  !
  ! Stopping criterion test with the 2-norm of the residual RESIDUAL_NORM
  ! already available, for instance reduced together with other dot products
  ! (s-step CG), so there is no global reduction here. Same test, trace and
  ! ITMAX handling as psb_check_conv. Valid only for the 2-norm criteria (bn2,
  ! rn2_abs, rrn2). With any other criterion INFO is an error and the caller
  ! must use psb_check_conv (see psb_conv_uses_rn2).
  !
  ! One version for each real kind of the norm, single (s and c) and
  ! double (d and z), the values in STOPDAT are always double precision.
  !
  function psb_s_check_conv_rn2(methdname, iteration, residual_norm, desc_a, stopdat, info) result(converged)
    use psb_base_mod
    implicit none
    character(len = *), intent(in)  :: methdname
    integer(psb_ipk_), intent(in)   :: iteration
    real(psb_spk_), intent(in)      :: residual_norm
    type(psb_desc_type), intent(in) :: desc_a
    type(psb_itconv_type)           :: stopdat
    integer(psb_ipk_), intent(out)  :: info
    logical :: converged

    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: my_rank, num_procs

    info      = psb_success_
    converged = .false.
    ctxt      = desc_a%get_context()
    call psb_info(ctxt, my_rank, num_procs)

    select case(stopdat%controls(psb_ik_stopc_))
      case(psb_istop_bn2_)
        stopdat%values(psb_ik_rn2_)    = residual_norm
        stopdat%values(psb_ik_errnum_) = residual_norm
        stopdat%values(psb_ik_errden_) = stopdat%values(psb_ik_bn2_)
      case(psb_istop_rn2_abs_)
        stopdat%values(psb_ik_rn2_abs_) = residual_norm
        stopdat%values(psb_ik_errnum_)  = residual_norm
        stopdat%values(psb_ik_errden_)  = done
      case(psb_istop_rrn2_)
        stopdat%values(psb_ik_rn2_)    = residual_norm
        stopdat%values(psb_ik_errnum_) = residual_norm
        stopdat%values(psb_ik_errden_) = stopdat%values(psb_ik_r0n2_)
      case default
        info = psb_err_internal_error_
        call psb_errpush(info, 'psb_check_conv_rn2', a_err = "not a 2-norm stopping criterion")
        return
    end select

    if(stopdat%values(psb_ik_errden_) == dzero) then
      converged = (stopdat%values(psb_ik_errnum_) <= stopdat%values(psb_ik_eps_))
    else
      converged = (stopdat%values(psb_ik_errnum_) <= &
           & stopdat%values(psb_ik_eps_) * stopdat%values(psb_ik_errden_))
    end if

    converged = (converged .or. (stopdat%controls(psb_ik_itmax_) <= iteration))

    if((stopdat%controls(psb_ik_trace_) > 0) .and. &
      & ((mod(iteration, stopdat%controls(psb_ik_trace_)) == 0) .or. converged)) then
      call log_conv(methdname, my_rank, iteration, ione, stopdat%values(psb_ik_errnum_), &
           & stopdat%values(psb_ik_errden_), stopdat%values(psb_ik_eps_))
    end if
  end function psb_s_check_conv_rn2

  function psb_d_check_conv_rn2(methdname, iteration, residual_norm, desc_a, stopdat, info) result(converged)
    use psb_base_mod
    implicit none
    character(len = *), intent(in)  :: methdname
    integer(psb_ipk_), intent(in)   :: iteration
    real(psb_dpk_), intent(in)      :: residual_norm
    type(psb_desc_type), intent(in) :: desc_a
    type(psb_itconv_type)           :: stopdat
    integer(psb_ipk_), intent(out)  :: info
    logical :: converged

    type(psb_ctxt_type) :: ctxt
    integer(psb_ipk_)   :: my_rank, num_procs

    info      = psb_success_
    converged = .false.
    ctxt      = desc_a%get_context()
    call psb_info(ctxt, my_rank, num_procs)

    select case(stopdat%controls(psb_ik_stopc_))
      case(psb_istop_bn2_)
        stopdat%values(psb_ik_rn2_)    = residual_norm
        stopdat%values(psb_ik_errnum_) = residual_norm
        stopdat%values(psb_ik_errden_) = stopdat%values(psb_ik_bn2_)
      case(psb_istop_rn2_abs_)
        stopdat%values(psb_ik_rn2_abs_) = residual_norm
        stopdat%values(psb_ik_errnum_)  = residual_norm
        stopdat%values(psb_ik_errden_)  = done
      case(psb_istop_rrn2_)
        stopdat%values(psb_ik_rn2_)    = residual_norm
        stopdat%values(psb_ik_errnum_) = residual_norm
        stopdat%values(psb_ik_errden_) = stopdat%values(psb_ik_r0n2_)
      case default
        info = psb_err_internal_error_
        call psb_errpush(info, 'psb_check_conv_rn2', a_err = "not a 2-norm stopping criterion")
        return
    end select

    if(stopdat%values(psb_ik_errden_) == dzero) then
      converged = (stopdat%values(psb_ik_errnum_) <= stopdat%values(psb_ik_eps_))
    else
      converged = (stopdat%values(psb_ik_errnum_) <= &
           & stopdat%values(psb_ik_eps_) * stopdat%values(psb_ik_errden_))
    end if

    converged = (converged .or. (stopdat%controls(psb_ik_itmax_) <= iteration))

    if((stopdat%controls(psb_ik_trace_) > 0) .and. &
      & ((mod(iteration, stopdat%controls(psb_ik_trace_)) == 0) .or. converged)) then
      call log_conv(methdname, my_rank, iteration, ione, stopdat%values(psb_ik_errnum_), &
           & stopdat%values(psb_ik_errden_), stopdat%values(psb_ik_eps_))
    end if
  end function psb_d_check_conv_rn2

  ! Value of the residual 2-norm below which psb_check_conv_rn2 reports
  ! convergence. Valid only when psb_conv_uses_rn2(stopdat) is true, the
  ! denominators are set by psb_init_conv.
  function psb_conv_target_rn2(stopdat) result(target_norm)
    implicit none
    type(psb_itconv_type), intent(in) :: stopdat
    real(psb_dpk_) :: target_norm

    real(psb_dpk_) :: denominator

    select case(stopdat%controls(psb_ik_stopc_))
      case(psb_istop_bn2_)
        denominator = stopdat%values(psb_ik_bn2_)
      case(psb_istop_rrn2_)
        denominator = stopdat%values(psb_ik_r0n2_)
      case default
        denominator = done
    end select
    if(denominator == dzero) denominator = done
    target_norm = stopdat%values(psb_ik_eps_) * denominator
  end function psb_conv_target_rn2

  ! Is the stopping criterion in STOPDAT based on the 2-norm of the residual?
  function psb_conv_uses_rn2(stopdat) result(uses_rn2)
    implicit none
    type(psb_itconv_type), intent(in) :: stopdat
    logical :: uses_rn2

    select case(stopdat%controls(psb_ik_stopc_))
      case(psb_istop_bn2_, psb_istop_rn2_abs_, psb_istop_rrn2_)
        uses_rn2 = .true.
      case default
        uses_rn2 = .false.
    end select
  end function psb_conv_uses_rn2

end module psb_base_linsolve_conv_mod
