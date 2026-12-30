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
! File: psb_lasb.f90
!
! Subroutine: psb_lasb_vect, _vect_r2 and _multivect
!    Assembles a dense vector, an array of vectors or a multivector
!    for PSBLAS routines. 
!    Since the allocation may have been called with the desciptor 
!    in the build state we make sure that X has a number of rows 
!    allowing for the halo indices, reallocating if necessary. 
!    We also call the halo routine for good measure.
!    However, sometimes we need to create temporary vectors whose contents
!    will be initialized through some subsequent call to geaxpby or similar;
!    for this situation we provide the SCRATCH flag. 
!    
! 
! Arguments: 
!    x       - type(psb_l_vect_type) The matrix to be assembled.
!    desc_a  - type(psb_desc_type).    The communication descriptor.
!    info    - integer.                return code
!    mold    - type(psb_l_base_vect_type), optional   A mold for the inner storage format
!    scratch - logical, optional       If true, allocate without checking/zeroing contents.
!                                      default: .false.
!    
subroutine psb_lasb_vect(x, desc_a, info, mold, scratch, dupl)
  use psb_base_mod, psb_protect_name => psb_lasb_vect
  implicit none
  type(psb_l_vect_type), intent(inout) :: x
  type(psb_desc_type), intent(in)      :: desc_a
  integer(psb_ipk_), intent(out)       :: info
  class(psb_l_base_vect_type), intent(in), optional :: mold
  logical, intent(in), optional                     :: scratch
  integer(psb_ipk_), optional, intent(in)           :: dupl

  ! local variables
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me
  integer(psb_ipk_)   :: i1sz, nrow, ncol, err_act, dupl_
  logical             :: scratch_
  integer(psb_ipk_)   :: debug_level, debug_unit
  character(len=20)   :: name, ch_err

  info = psb_success_
  name = 'psb_lgeasb_v'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

  ctxt        = desc_a%get_context()
  debug_unit  = psb_get_debug_unit()
  debug_level = psb_get_debug_level()

  scratch_ = .false.
  if(present(scratch)) scratch_ = scratch
  
  call psb_info(ctxt, me, np)
  ! ...verify blacs grid correctness.
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  else if(.not. desc_a%is_ok()) then
    info = psb_err_invalid_cd_state_
    call psb_errpush(info, name)
    goto 9999
  end if

  nrow = desc_a%get_local_rows()
  ncol = desc_a%get_local_cols()
  if(debug_level >= psb_debug_ext_) &
       & write(debug_unit, *) me, ' ', trim(name), ': sizes: ', nrow, ncol

  dupl_ = x%get_dupl()
  if(psb_get_vasb_newins()) then 
    if(scratch_) then 
      call x%free(info)
      call x%bld(ncol, mold=mold, scratch=scratch_)
    else
      if(x%is_bld().and.present(dupl)) then
        call x%set_dupl(dupl)
        dupl_ = dupl
      end if
      
      if(x%is_remote_build()) then
        block
          integer(psb_lpk_), allocatable :: lvx(:)
          integer(psb_lpk_), allocatable  :: vx(:)
          integer(psb_ipk_), allocatable :: ivx(:) 
          integer(psb_ipk_) :: nrmv, nx, i
          
          nrmv = x%get_nrmv()        
          call psb_remote_vect(nrmv, x%rmtv, x%rmidx, desc_a, vx, lvx, info)
          nx = size(vx)
          call psb_realloc(nx, ivx, info)
          call desc_a%g2l(lvx, ivx, info, owned = .true.)
          call x%ins(nx, ivx, vx, nrow, info)
        end block
      end if
      
      call x%asb(ncol, info, scratch=scratch)
      ! ..update halo elements..
      call psb_halo(x, desc_a, info)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_halo')
        goto 9999
      end if
      call x%cnv(mold)
    end if
    if(debug_level >= psb_debug_ext_) write(debug_unit, *) me, ' ', trim(name), ': end'
  else
    if(scratch_) then 
      call x%free(info)
      call x%bld(ncol, mold=mold)
    else
      if(x%is_bld().and.present(dupl)) then
        dupl_ = dupl
      end if
      if(x%is_remote_build()) then
        block
          integer(psb_lpk_), allocatable :: lvx(:)
          integer(psb_lpk_), allocatable  :: vx(:)
          integer(psb_ipk_), allocatable :: ivx(:) 
          integer(psb_ipk_) :: nrmv, nx, i

          nrmv = x%get_nrmv()        
          call psb_remote_vect(nrmv, x%rmtv, x%rmidx, desc_a, vx, lvx, info)
          nx = size(vx)
          call psb_realloc(nx, ivx, info)
          call desc_a%g2l(lvx, ivx, info, owned = .true.)
          call x%ins(nx, ivx, vx, nrow, info)
        end block
      end if

      call x%asb(ncol, info, scratch=scratch)
      ! ..update halo elements..
      call psb_halo(x, desc_a, info)
      if(info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_halo')
        goto 9999
      end if
      call x%cnv(mold)
    end if
    if(debug_level >= psb_debug_ext_) write(debug_unit, *) me, ' ', trim(name), ': end'
  end if

  call prepare_device_halo(x, desc_a, psb_comm_halo_, info)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err='prepare_device_halo')
    goto 9999
  end if

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return

contains

  !
  !> \brief Prepare the halo exchange of a vector stored on the device.
  !!
  !! The communication buffer is allocated here for the exchange list of DESC_A
  !! selected by DATA, so that it is not allocated inside a solve. If the
  !! buffer is new, one exchange is done with it. The first exchange is slow,
  !! because MPI has to set up the communication, and it is better to pay for
  !! it here than in the first solve.
  !!
  !! Nothing happens for the vectors on the host, or if the halo exchange does
  !! not use device buffers.
  !!
  !! Collective, all the processes of the context of DESC_A must call it.
  !!
  !! \param x       the vector, already assembled. Its halo entries are updated
  !!                if the exchange is done
  !! \param desc_a  the descriptor with the exchange lists of X
  !! \param data    which exchange list, as in psb_halo: psb_comm_halo_,
  !!                psb_comm_ovr_, psb_comm_ext_ or psb_comm_mov_.
  !!                psb_geasb uses psb_comm_halo_
  !! \param info    return code, psb_success_ if there are no errors
  !
  subroutine prepare_device_halo(x, desc_a, data, info)
    type(psb_l_vect_type), intent(inout) :: x
    type(psb_desc_type), intent(in), target :: desc_a  !< target: EXCHANGE_LIST points into it
    integer(psb_ipk_), intent(in)        :: data
    integer(psb_ipk_), intent(out)       :: info

    class(psb_i_base_vect_type), pointer :: exchange_list  !< list selected by DATA
    integer(psb_ipk_) :: n_exchanges, n_recv, n_send       !< not used here
    integer(psb_ipk_) :: buffer_is_new  !< -1 no device buffer, 0 same as before, 1 new

    info = psb_success_
    if(.not. allocated(x%v)) return

    call desc_a%get_list_p(data, exchange_list, n_exchanges, n_recv, n_send, info)
    if(info /= psb_success_) return

    call x%v%dev_comm_reserve(size(exchange_list%v, kind=psb_ipk_), buffer_is_new)
    if(buffer_is_new < 0) return

    ! The exchange is collective. If the buffer of one process is new, all the
    ! processes take part
    call psb_max(desc_a%get_context(), buffer_is_new)
    if(buffer_is_new > 0) call psb_halo(x, desc_a, info, data=data)
  end subroutine prepare_device_halo

end subroutine psb_lasb_vect

subroutine psb_lasb_vect_r2(x, desc_a, info, mold, scratch, dupl)
  use psb_base_mod, psb_protect_name => psb_lasb_vect_r2
  implicit none
  type(psb_desc_type), intent(in)      :: desc_a
  type(psb_l_vect_type), intent(inout) :: x(:)
  integer(psb_ipk_), intent(out)       :: info
  class(psb_l_base_vect_type), intent(in), optional :: mold
  logical, intent(in), optional                     :: scratch
  integer(psb_ipk_), optional, intent(in)           :: dupl

  ! local variables
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, i, n 
  integer(psb_ipk_)   :: err_act
  integer(psb_ipk_)   :: debug_level, debug_unit
  character(len=20)   :: name, ch_err

  info = psb_success_
  name = 'psb_lgeasb_v'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_ 
    goto 9999
  end if

  ctxt        = desc_a%get_context()
  debug_unit  = psb_get_debug_unit()
  debug_level = psb_get_debug_level()

  call psb_info(ctxt, me, np)
  ! ...verify blacs grid correctness.
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  else if(.not. desc_a%is_ok()) then
    info = psb_err_invalid_cd_state_
    call psb_errpush(info, name)
    goto 9999
  end if
  n = size(x)
  do i = 1, n
    call psb_geasb(x(i), desc_a, info, mold, scratch, dupl)
  end do

  if(debug_level >= psb_debug_ext_) write(debug_unit, *) me, ' ', trim(name), ': end'

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_lasb_vect_r2

subroutine psb_lasb_multivect(x, desc_a, info, mold, scratch, n, dupl)
  use psb_base_mod, psb_protect_name => psb_lasb_multivect
  implicit none
  type(psb_l_multivect_type), intent(inout) :: x
  type(psb_desc_type), intent(in)           :: desc_a
  integer(psb_ipk_), intent(out)            :: info
  class(psb_l_base_multivect_type), intent(in), optional  :: mold
  logical, intent(in), optional                           :: scratch
  integer(psb_ipk_), intent(in), optional                 :: n, dupl

  ! Local variables
  type(psb_ctxt_type) :: ctxt
  integer(psb_mpk_)   :: np, me
  integer(psb_ipk_)   :: nrow, ncol, err_act, n_, dupl_, checks(3)
  logical :: scratch_
  
  integer(psb_ipk_)   :: debug_level, debug_unit
  character(len=20)   :: name

  info = psb_success_
  if(psb_errstatus_fatal()) return

  call psb_erractionsave(err_act)
  name = 'psb_lasb_multivect'

  ctxt        = desc_a%get_context()
  debug_unit  = psb_get_debug_unit()
  debug_level = psb_get_debug_level()

  scratch_ = .false.
  if(present(scratch)) scratch_ = scratch

  n_ = ione
  if(allocated(x%v)) n_ = x%get_ncols()
  if(present(n)) n_ = n
  dupl_ = x%get_dupl()
  if(dupl_ == psb_dupl_null_) dupl_ = psb_dupl_def_
  if(present(dupl)) dupl_ = dupl

  call psb_info(ctxt, me, np)

  ! ...verify blacs grid correctness.
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  else if(.not. desc_a%is_ok()) then
    info = psb_err_invalid_cd_state_
    call psb_errpush(info, name)
    goto 9999
  end if

  nrow = desc_a%get_local_rows()
  ncol = desc_a%get_local_cols()
  if(debug_level >= psb_debug_ext_) &
      & write(debug_unit, *) me, ' ', trim(name), ': sizes: ', nrow, ncol

  if(n_ < 0 .or. .not.any(dupl_ == [psb_dupl_add_,psb_dupl_ovwrt_,psb_dupl_err_])) &
       & info = psb_err_invalid_input_

  if(scratch_) then
    if(info /= psb_success_) goto 9000
    call x%free(info)
    if(info /= psb_success_) goto 9999
    call x%bld(ncol, n_, mold = mold, scratch = .true.)
    call x%set_dupl(dupl_)
  else
    ! Only a deferred build can change how earlier insertions are combined.
    if(.not.allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
    else if(n_ /= x%get_ncols()) then
      info = psb_err_invalid_mvect_size_
    else if(present(dupl)) then
      if(dupl_ /= x%get_dupl() .and. .not.(psb_get_vasb_newins() .and. x%is_bld())) &
           & info = psb_err_invalid_input_
    end if
    checks = [info,dupl_,-dupl_]
    call psb_max(ctxt,checks)
    info = checks(1)
    if(info /= psb_success_) goto 9000
    if(checks(2) /= -checks(3)) then
      info = psb_err_parm_differs_among_procs_
      call psb_errpush(info,name,i_err=[7_psb_ipk_])
      goto 9999
    end if
    call x%set_dupl(dupl_)

    ! Append incoming rows after owned rows, in sender rank order. Even
    ! processes with an empty send buffer can own rows from other ranks.
    if(x%is_remote_build()) then
      block
        integer(psb_lpk_), allocatable :: global_rows(:)
        integer(psb_ipk_), allocatable :: local_rows(:)
        integer(psb_lpk_), allocatable :: values(:,:)
        integer(psb_ipk_) :: nr

        call psb_remote_vect(x%get_nrmv(),x%rmtv,x%rmidx,desc_a,values,global_rows,info)
        if(info /= psb_success_) goto 9999
        call x%set_nrmv(izero)
        nr = size(global_rows,kind=psb_ipk_)
        if(nr > 0) then
          call psb_realloc(nr,local_rows,info)
          if(info == psb_success_) call desc_a%g2l(global_rows,local_rows,info,owned=.true.)
          if(info == psb_success_) then
            if(any(local_rows < 1 .or. local_rows > nrow)) info = psb_err_inconsistent_index_lists_
          end if
          if(info == psb_success_) call x%ins(nr,local_rows,values,nrow,info)
        end if
      end block
    end if
    if(info == psb_success_) call x%asb(ncol, n_, info)
    ! A duplicate can be visible on just one owner. No rank may proceed
    ! to halo exchange if any owner rejected the assembly.
    call psb_max(ctxt,info)
    if(info /= psb_success_) goto 9000
    ! ..update halo elements..
    call psb_halo(x, desc_a, info)
    if(info /= psb_success_) then
      info = psb_err_from_subroutine_
      call psb_errpush(info, name, a_err = 'psb_halo')
      goto 9999
    end if
    if(present(mold)) then
      call x%cnv(mold)
    end if
  end if

  ! Both scratch allocation and conversion can replace the assembled storage.
  if (.not. allocated(x%v) .or. psb_errstatus_fatal()) then
    info = psb_err_from_subroutine_
    call psb_errpush(info, name, a_err = 'multivector build')
    goto 9999
  end if
  call x%set_asb()

  if(debug_level >= psb_debug_ext_) write(debug_unit, *) me, ' ', trim(name), ': end'

  call psb_erractionrestore(err_act)
  return

9000 call psb_errpush(info, name)
9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_lasb_multivect
