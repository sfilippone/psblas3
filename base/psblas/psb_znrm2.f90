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
! File: psb_znrm2.f90
!
! Function: psb_znrm2
!    Computes the norm2 of a distributed vector, 
!
!    norm2 := sqrt ( sub( X )**C * sub( X ) )
!
!    where sub( X ) denotes X(:, JX).
!
! Arguments:
!    x(:, :) -  complex              The input vector containing the entries of sub( X ).
!    desc_a -  type(psb_desc_type). The communication descriptor.
!    info   -  integer.             Return code
!    jx     -  integer(optional).   The column offset for sub( X ).
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
function psb_znrm2(x, desc_a, info, jx, global) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  implicit none
  complex(psb_dpk_), intent(in)      ::  x(:, :)
  type(psb_desc_type), intent(in) :: desc_a
  integer(psb_ipk_), intent(out)  :: info
  integer(psb_ipk_), intent(in), optional :: jx
  logical, intent(in), optional           :: global
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, ijx, iy, ijy, m
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2'
  info = psb_success_
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_ 
    goto 9999
  end if

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  ix = 1
  ijx = 1
  if(present(jx)) ijx = jx

  global_ = .true.
  if(present(global)) global_ = global

  m = desc_a%get_global_rows()
  ldx = size(x, 1)
  call psb_chkvect(m, lone, ldx, ix, ijx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = dznrm2(int(ndim, kind = psb_mpk_), x(iix:, jjx), int(ione, kind = psb_mpk_))

    ! adjust because overlapped elements are computed more than once
    do i = 1, size(desc_a%ovrlap_elem, 1)
      idx = desc_a%ovrlap_elem(i, 1)
      ndm = desc_a%ovrlap_elem(i, 2)
      dd = real(ndm-1) / real(ndm)
      res = res * sqrt(done - dd*(abs(x(idx, jjx))/res)**2)
    end do
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2

!!$
!!$              Parallel Sparse BLAS  version 3.5
!!$    (C) Copyright 2006-2018
!!$                       Salvatore Filippone    University of Rome Tor Vergata
!!$                       Alfredo Buttari
!!$
!!$  Redistribution and use in source and binary forms, with or without
!!$  modification, are permitted provided that the following conditions
!!$  are met:
!!$    1. Redistributions of source code must retain the above copyright
!!$       notice, this list of conditions and the following disclaimer.
!!$    2. Redistributions in binary form must reproduce the above copyright
!!$       notice, this list of conditions, and the following disclaimer in the
!!$       documentation and/or other materials provided with the distribution.
!!$    3. The name of the PSBLAS group or the names of its contributors may
!!$       not be used to endorse or promote products derived from this
!!$       software without specific prior written permission.
!!$
!!$  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!!$  ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!!$  TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!!$  PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE PSBLAS GROUP OR ITS CONTRIBUTORS
!!$  BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!!$  CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!!$  SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!!$  INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!!$  CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!!$  ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!!$  POSSIBILITY OF SUCH DAMAGE.
!!$
!!$
!
! Function: psb_znrm2
!    Computes the norm2 of a distributed vector, 
!
!    norm2 := sqrt ( X**C * X)
!
! Arguments:
!    x(:)   -  complex               The input vector containing the entries of X.
!    desc_a -  type(psb_desc_type).  The communication descriptor.
!    info   -  integer.              Return code
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
function psb_znrm2v(x, desc_a, info, global) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  implicit none
  complex(psb_dpk_), intent(in)      :: x(:)
  type(psb_desc_type), intent(in) :: desc_a
  integer(psb_ipk_), intent(out)  :: info
  logical, intent(in), optional :: global
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2v'
  info = psb_success_
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = size(x, 1)
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = dznrm2(int(ndim, kind = psb_mpk_), x, int(ione, kind = psb_mpk_))

    ! adjust because overlapped elements are computed more than once
    do i = 1, size(desc_a%ovrlap_elem, 1)
      idx = desc_a%ovrlap_elem(i, 1)
      ndm = desc_a%ovrlap_elem(i, 2)
      dd = real(ndm-1)/real(ndm)
      res = res * sqrt(done - dd*(abs(x(idx))/res)**2)
    end do
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2v

subroutine psb_znrm2_mvect_array(res, x, desc, global)
  use psb_base_mod, psb_protect_name => psb_znrm2_mvect_array
  implicit none
  real(psb_dpk_), intent(out) :: res
  complex(psb_dpk_), intent(in) :: x(:,:)
  type(psb_desc_type), intent(in) :: desc
  logical, intent(in), optional :: global
  type(psb_ctxt_type) :: ctxt
  integer(psb_mpk_) :: me, np
  integer(psb_ipk_) :: nr, i, idx, ndm
  real(psb_dpk_) :: fraction, row_norm
  logical :: global_

  global_ = .true.
  if (present(global)) global_ = global
  ctxt = desc%get_context()
  nr = desc%get_local_rows()
  if (desc%is_repl()) then
    call psb_info(ctxt, me, np)
    if (me /= psb_root_) nr = 0
  end if

  res = norm2(abs(x(1:nr,:)))
  ! Use the vector norm's overlap correction on each row's contribution to ||X||_F**2.
  if (allocated(desc%ovrlap_elem) .and. .not. desc%is_repl()) then
    do i = 1, size(desc%ovrlap_elem,1,kind=psb_ipk_)
      if (res == dzero) exit
      idx = desc%ovrlap_elem(i,1)
      ndm = desc%ovrlap_elem(i,2)
      fraction = real(ndm-1,psb_dpk_)/real(ndm,psb_dpk_)
      row_norm = norm2(abs(x(idx,:)))
      res = res * sqrt(done - fraction*(row_norm/res)**2)
    end do
  end if
  if (global_) call psb_nrm2(ctxt, res)
end subroutine psb_znrm2_mvect_array

! Function: psb_znrm2_vect
!    Computes the norm2 of a distributed vector, 
!
!    norm2 := sqrt ( X**C * X)
!
! Arguments:
!    x      -  type(psb_z_vect_type) The input vector containing the entries of X.
!    desc_a -  type(psb_desc_type).  The communication descriptor.
!    info   -  integer.              Return code
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
function psb_znrm2_vect(x, desc_a, info, global) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  use psb_z_vect_mod
  implicit none
  type(psb_z_vect_type), intent(inout)  :: x
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  logical, intent(in), optional :: global
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2v'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_ 
    goto 9999
  end if
  info = psb_success_

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  if(.not. allocated(x%v)) then
    info = psb_err_invalid_vect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = x%get_nrows()
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = x%nrm2(ndim)
    ! adjust because overlapped elements are computed more than once
    if(size(desc_a%ovrlap_elem, 1)>0) then
      if(x%is_dev()) call x%sync()
      do i = 1, size(desc_a%ovrlap_elem, 1)
        idx = desc_a%ovrlap_elem(i, 1)
        ndm = desc_a%ovrlap_elem(i, 2)
        dd = dble(ndm-1)/dble(ndm)
        res = res * sqrt(done - dd*(abs(x%v%v(idx))/res)**2)
      end do
    end if
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2_vect

function psb_znrm2_mvect_full(x, desc_a, info, global) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  use psb_z_multivect_mod
  implicit none
  type(psb_z_multivect_type), intent(inout) :: x
  type(psb_desc_type), intent(in)           :: desc_a
  integer(psb_ipk_), intent(out)            :: info
  logical, intent(in), optional :: global
  real(psb_dpk_), allocatable :: res(:)

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx,  nr, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  integer(psb_ipk_)   :: ovrlap_size
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2v'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_ 
    goto 9999
  end if
  info = psb_success_

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  if(.not. allocated(x%v)) then
    info = psb_err_invalid_mvect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = x%get_nrows()
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  nr = desc_a%get_local_rows()
  if(nr > 0) then
    res = x%nrm2(nr)

    ! adjust because overlapped elements are computed more than once
    ovrlap_size = size(desc_a%ovrlap_elem, 1)
    if(ovrlap_size > 0) then
      if(x%v%is_dev()) call x%sync()

      do i = 1, ovrlap_size
        idx = desc_a%ovrlap_elem(i, 1)
        ndm = desc_a%ovrlap_elem(i, 2)
        dd = dble(ndm-1)/dble(ndm)
        where(res /= dzero) res = res * sqrt(done - dd * (abs(x%v%v(idx, :))/res)**2)
      end do
    end if
  else
    allocate(res(x%get_ncols()), source=dzero)
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2_mvect_full

function psb_znrm2_mvect_idxs(x, idx_x, desc_a, info, global) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  use psb_z_multivect_mod
  implicit none
  type(psb_z_multivect_type), intent(inout) :: x
  integer(psb_ipk_), intent(in)             :: idx_x
  type(psb_desc_type), intent(in)           :: desc_a
  integer(psb_ipk_), intent(out)            :: info
  logical, intent(in), optional :: global
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, nr, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  integer(psb_ipk_)   :: ovrlap_size
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2v'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_ 
    goto 9999
  end if
  info = psb_success_

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  if(.not. allocated(x%v)) then
    info = psb_err_invalid_mvect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = x%get_nrows()
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  nr = desc_a%get_local_rows()
  if(nr > 0) then
    res = x%nrm2(nr, idx_x)

    ! adjust because overlapped elements are computed more than once
    ovrlap_size = size(desc_a%ovrlap_elem, 1)
    if((ovrlap_size > 0) .and. (res /= dzero)) then
      if(x%v%is_dev()) call x%sync()

      do i = 1, ovrlap_size
        idx = desc_a%ovrlap_elem(i, 1)
        ndm = desc_a%ovrlap_elem(i, 2)
        dd = dble(ndm-1)/dble(ndm)
        res = res * sqrt(done - dd * (abs(x%v%v(idx, idx_x))/res)**2)
      end do
    end if
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2_mvect_idxs


! Function: psb_znrm2_weight_vect
!    Computes the weighted norm2 of a distributed vector, 
!
!    norm2 := sqrt ( (w.*X)**C * (w.*X))
!
! Arguments:
!    x      -  type(psb_z_vect_type) The input vector containing the entries of X.
!    w      -  type(psb_z_vect_type) The input vector containing the entries of W.
!    desc_a -  type(psb_desc_type).  The communication descriptor.
!    info   -  integer.              Return code
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
function psb_znrm2_weight_vect(x, w, desc_a, info, global, aux) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  use psb_z_vect_mod
  implicit none
  type(psb_z_vect_type), intent(inout) :: x
  type(psb_z_vect_type), intent(inout) :: w
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  logical, intent(in), optional                   :: global
  type(psb_z_vect_type), intent(inout), optional  :: aux
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  logical             :: global_
  real(psb_dpk_)      :: dznrm2, dd
  character(len = 20) :: name, ch_err

  name = 'psb_znrm2v_weight'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if
  info = psb_success_

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  if(.not. allocated(x%v)) then
    info = psb_err_invalid_vect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = x%get_nrows()
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = x%nrm2(ndim, w, aux)

    ! adjust because overlapped elements are computed more than once
    if(size(desc_a%ovrlap_elem, 1)>0) then
      if(x%is_dev()) call x%sync()
      do i = 1, size(desc_a%ovrlap_elem, 1)
        idx = desc_a%ovrlap_elem(i, 1)
        ndm = desc_a%ovrlap_elem(i, 2)
        dd = dble(ndm-1)/dble(ndm)
        res = res * sqrt(done - dd*(abs(x%v%v(idx))/res)**2)
      end do
    end if
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2_weight_vect

! Function: psb_znrm2_weight_vect
!    Computes the weighted norm2 of a distributed vector with respect to a mask
!    contained in the vector id.
!
!    norm2 := sqrt ( (w(id > 0).*X(id > 0))**C * (w(id > 0).*X(id > 0)))
!
! Arguments:
!    x      -  type(psb_z_vect_type) The input vector containing the entries of X.
!    w      -  type(psb_z_vect_type) The input vector containing the entries of W.
!    id     -  type(psb_z_vect_type) The inpute vector containing the mask
!    desc_a -  type(psb_desc_type).  The communication descriptor.
!    info   -  integer.              Return code
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
function psb_znrm2_weightmask_vect(x, w, idv, desc_a, info, global, aux) result(res)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  use psb_z_vect_mod
  implicit none
  type(psb_z_vect_type), intent(inout)  :: x
  type(psb_z_vect_type), intent(inout)  :: w
  type(psb_z_vect_type), intent(inout)  :: idv
  type(psb_desc_type), intent(in)       :: desc_a
  integer(psb_ipk_), intent(out)        :: info
  logical, intent(in), optional                   :: global
  type(psb_z_vect_type), intent(inout), optional  :: aux
  real(psb_dpk_)  :: res

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  logical             :: global_
  real(psb_dpk_)      :: dznrm2, dd
  character(len = 20) :: name, ch_err

  name = 'psb_znrm2v_weightmask'
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if
  info = psb_success_

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  if(.not. allocated(x%v)) then
    info = psb_err_invalid_vect_state_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = x%get_nrows()
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = x%nrm2(ndim, w, idv, info, aux)

    ! adjust because overlapped elements are computed more than once
    if(size(desc_a%ovrlap_elem, 1)>0) then
      if(x%is_dev()) call x%sync()
      do i = 1, size(desc_a%ovrlap_elem, 1)
        idx = desc_a%ovrlap_elem(i, 1)
        ndm = desc_a%ovrlap_elem(i, 2)
        dd = dble(ndm-1)/dble(ndm)
        res = res * sqrt(done - dd*(abs(x%v%v(idx))/res)**2)
      end do
    end if
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end function psb_znrm2_weightmask_vect

!!$
!!$              Parallel Sparse BLAS  version 3.5
!!$    (C) Copyright 2006-2018
!!$                       Salvatore Filippone    University of Rome Tor Vergata
!!$                       Alfredo Buttari
!!$
!!$  Redistribution and use in source and binary forms, with or without
!!$  modification, are permitted provided that the following conditions
!!$  are met:
!!$    1. Redistributions of source code must retain the above copyright
!!$       notice, this list of conditions and the following disclaimer.
!!$    2. Redistributions in binary form must reproduce the above copyright
!!$       notice, this list of conditions, and the following disclaimer in the
!!$       documentation and/or other materials provided with the distribution.
!!$    3. The name of the PSBLAS group or the names of its contributors may
!!$       not be used to endorse or promote products derived from this
!!$       software without specific prior written permission.
!!$
!!$  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!!$  ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!!$  TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!!$  PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE PSBLAS GROUP OR ITS CONTRIBUTORS
!!$  BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!!$  CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!!$  SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!!$  INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!!$  CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!!$  ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!!$  POSSIBILITY OF SUCH DAMAGE.
!!$
!!$
!
! Subroutine: psb_znrm2vs
!    Computes the norm2 of a distributed vector, subroutine version
!
!    norm2 := sqrt ( X**C * X)
!
! Arguments:
!    res    -  real                  The result.
!    x(:)   -  complex               The input vector containing the entries of X.
!    desc_a -  type(psb_desc_type).  The communication descriptor.
!    info   -  integer.              Return code
!    global -  logical(optional)    Whether to perform the global reduction, default: .true.
!
subroutine psb_znrm2vs(res, x, desc_a, info, global)
  use psb_desc_mod
  use psb_check_mod
  use psb_error_mod
  use psb_penv_mod
  implicit none
  real(psb_dpk_), intent(out)     :: res
  complex(psb_dpk_), intent(in)      :: x(:)
  type(psb_desc_type), intent(in) :: desc_a
  integer(psb_ipk_), intent(out)  :: info
  logical, intent(in), optional :: global

  ! locals
  type(psb_ctxt_type) :: ctxt
  integer(psb_ipk_)   :: np, me, err_act, iix, jjx, ndim, i, id, idx, ndm, ldx
  integer(psb_lpk_)   :: ix, jx, iy, ijy, m
  logical             :: global_
  character(len = 20) :: name, ch_err
  real(psb_dpk_)      :: dznrm2, dd

  name = 'psb_znrm2'
  info = psb_success_
  call psb_erractionsave(err_act)
  if(psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

  ctxt = desc_a%get_context()

  call psb_info(ctxt, me, np)
  if(np == -1) then
    info = psb_err_context_error_
    call psb_errpush(info, name)
    goto 9999
  endif

  global_ = .true.
  if(present(global)) global_ = global

  ix = 1
  jx = 1
  m = desc_a%get_global_rows()
  ldx = size(x, 1)
  call psb_chkvect(m, lone, ldx, ix, jx, desc_a, info, iix, jjx)
  if(info /= psb_success_) then
    info = psb_err_from_subroutine_
    ch_err = 'psb_chkvect'
    call psb_errpush(info, name, a_err = ch_err)
  end if

  if(iix /= 1) then
    info = psb_err_ix_n1_iy_n1_unsupported_
    call psb_errpush(info, name)
    goto 9999
  end if

  if(desc_a%get_local_rows() > 0) then
    ndim = desc_a%get_local_rows()
    res = dznrm2(int(ndim, kind = psb_mpk_), x, int(ione, kind = psb_mpk_))

    ! adjust because overlapped elements are computed more than once
    do i = 1, size(desc_a%ovrlap_elem, 1)
      idx = desc_a%ovrlap_elem(i, 1)
      ndm = desc_a%ovrlap_elem(i, 2)
      dd = real(ndm-1)/real(ndm)
      res = res * sqrt(done - dd*(abs(x(idx))/res)**2)
    end do
  else
    res = dzero
  end if

  if(global_) call psb_nrm2(ctxt, res)

  call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_znrm2vs