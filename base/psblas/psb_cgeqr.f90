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
! File: cgeqr.p90
!
! Distributed thin Householder QR for a row-distributed multivector.
subroutine psb_cgeqr(x, r, desc, info, complete)
  use psb_base_mod, psb_protect_name => psb_cgeqr
  implicit none
  type(psb_c_multivect_type), intent(inout) :: x
  complex(psb_spk_), intent(inout) :: r(:,:)
  type(psb_desc_type), intent(in) :: desc
  integer(psb_ipk_), intent(out) :: info
  logical, optional, intent(in) :: complete
  complex(psb_spk_) :: work(0)

  ! Both entry points use the same error handler in the workspace routine.
  call psb_geqr(x, r, desc, info, work, complete)
end subroutine psb_cgeqr

subroutine psb_cgeqr_work(x, r, desc, info, work, complete)
  use psb_base_mod, psb_protect_name => psb_cgeqr_work
  use psb_c_base_multivect_mod, only : psb_c_qr_factor, psb_c_qr_apply, psb_c_qr_check_rank
  implicit none
  type(psb_c_multivect_type), intent(inout) :: x
  complex(psb_spk_), intent(inout) :: r(:,:), work(:)
  type(psb_desc_type), intent(in) :: desc
  integer(psb_ipk_), intent(out) :: info
  logical, optional, intent(in) :: complete

  type(psb_ctxt_type) :: ctxt
  integer(psb_mpk_) :: me, np, mask, partner, level, levels
  character(len=*), parameter :: name = 'psb_cgeqr'
  integer(psb_ipk_) :: n, nr, nc, m, i, err_act, device, overlap
  integer(psb_ipk_) :: settings(3), limits(9)
  integer(psb_ipk_) :: left_rows(bit_size(0_psb_mpk_)), height, right_height
  logical :: complete_
  integer(psb_ipk_), allocatable :: rows(:)
  logical, allocatable :: owned(:)
  complex(psb_spk_), allocatable :: factor(:,:), tau(:), root_r(:,:), other_r(:,:), &
    merge_factors(:,:,:), merge_tau(:,:), weight(:,:), children(:,:), local_q(:,:), q(:,:)

  info = psb_success_
  call psb_erractionsave(err_act)
  ctxt = desc%get_context()
  if (psb_errstatus_fatal()) then
    info = psb_err_internal_error_
    goto 9999
  end if

  call psb_info(ctxt, me, np)
  if (me < 0 .or. np < 1) then
    info = psb_err_context_error_
  else if (.not. desc%is_asb()) then
    info = psb_err_invalid_cd_state_
  end if
  if (info /= psb_success_) then
    call psb_errpush(info, name)
    goto 9999
  end if
  if (.not. allocated(x%v)) then
    info = psb_err_invalid_mvect_state_
  else if (.not. x%is_asb()) then
    info = psb_err_invalid_mvect_state_
  end if
  if (info /= psb_success_) then
    call psb_errpush(info, name, a_err='Unassembled multivector')
    goto 9999
  end if

  n = x%get_ncols()
  nr = desc%get_local_rows()
  nc = desc%get_local_cols()
  ! LAPACK dimensions and the MPI count of R use the MPI integer kind.
  if (nr < 0 .or. nc < nr .or. x%get_nrows() < nc .or. n < 0 .or. n > desc%get_global_rows() .or. &
      size(r,1,kind=psb_ipk_) < n .or. size(r,2,kind=psb_ipk_) < n .or. &
      int(n,psb_epk_)*int(n,psb_epk_) > huge(0_psb_mpk_) .or. nr > huge(0_psb_mpk_)) then
    info = psb_err_invalid_mvect_size_
    call psb_errpush(info, name, a_err='Invalid dimensions for X or R')
    goto 9999
  end if

  levels = bit_size(np) - leadz(np-1)
  complete_ = .false.
  if (present(complete)) complete_ = complete
  device = merge(1_psb_ipk_,0_psb_ipk_,x%v%has_device_qr())
  overlap = 0
  allocate(owned(nr), stat=info)
  if (info /= psb_success_) then
    info = psb_err_alloc_dealloc_
    call psb_errpush(info, name)
    goto 9999
  end if
  owned = .true.
  if (desc%is_repl()) then
    owned = (me == psb_root_)
  else if (allocated(desc%ovrlap_elem)) then
    if (size(desc%ovrlap_elem,1) > 0) overlap = 1
    do i = 1, size(desc%ovrlap_elem,1,kind=psb_ipk_)
      if (me /= desc%ovrlap_elem(i,3)) owned(desc%ovrlap_elem(i,1)) = .false.
    end do
  end if
  height = count(owned,kind=psb_ipk_)

  ! All ranks must follow the same QR tree and halo exchanges, including
  ! ranks that only send rows. Negated entries give the minima.
  settings = [n, device, merge(1_psb_ipk_,0_psb_ipk_,complete_)]
  limits = [settings, -settings, -height, overlap, merge(1_psb_ipk_,0_psb_ipk_,nc > nr)]
  call psb_max(ctxt, limits)
  if (limits(1) /= -limits(4)) then
    info = psb_err_invalid_mvect_size_
    call psb_errpush(info, name, a_err='Inconsistent block width across ranks')
    goto 9999
  end if
  if (any(limits(2:3) /= -limits(5:6))) then
    info = psb_err_invalid_mvect_state_
    call psb_errpush(info, name, a_err='Inconsistent QR settings across ranks')
    goto 9999
  end if
  if (n == 0) goto 9000

  allocate(rows(height), stat=info)
  if (info == psb_success_ .and. device == 0) then
    m = max(n,height)
    allocate(factor(m,n), tau(n), root_r(n,n), other_r(n,n), &
      merge_factors(2*n,n,levels), merge_tau(n,levels), weight(n,n), children(2*n,n), &
      local_q(m,n), q(nc,n), stat=info)
  end if
  if (info /= psb_success_) then
    info = psb_err_alloc_dealloc_
    call psb_errpush(info, name)
    goto 9999
  end if

  ! A short panel may select a padded row during Householder completion.
  ! Put physical rows first at each merge and undo that permutation on descent.
  left_rows = n
  if (complete_ .and. -limits(7) < n) then
    height = min(n,height)
    do level = 1, levels
      mask = ibset(0_psb_mpk_,level-1)
      partner = ieor(me,mask)
      if (btest(me,level-1)) then
        call psb_snd(ctxt,height,partner)
        exit
      end if
      if (partner >= np) cycle
      call psb_rcv(ctxt,right_height,partner)
      left_rows(level) = height
      height = min(n,height+right_height)
    end do
    if (me == psb_root_ .and. height < n) then
      info = psb_err_invalid_mvect_size_
      call psb_errpush(info, name, a_err='Too few independent rows for Q')
      goto 9999
    end if
  end if

  rows = pack([(i,i=1,nr)],owned)
  if (device /= 0) then
    call x%v%device_qr(rows, r(1:n,1:n), desc, info, complete_, left_rows(1:levels))
    if (info /= psb_success_) then
      call psb_errpush(info, name, a_err='device_qr')
      goto 9999
    end if
    goto 9000
  end if

  call x%qr_factor_local(rows, factor, tau, root_r, info)
  if (info /= psb_success_) then
    call psb_errpush(info, name, a_err='qr_factor_local')
    goto 9999
  end if

  ! Reduce only the triangular factors. Each parent saves the reflectors
  ! that map its coefficient block back to the two child blocks.
  do level = 1, levels
    mask = ibset(0_psb_mpk_,level-1)
    partner = ieor(me,mask)
    if (btest(me,level-1)) then
      call psb_snd(ctxt,root_r,partner)
      exit
    end if
    if (partner >= np) cycle
    call psb_rcv(ctxt,other_r,partner)
    height = left_rows(level)
    merge_factors(1:height,:,level) = root_r(1:height,:)
    merge_factors(height+1:height+n,:,level) = other_r
    if (height < n) merge_factors(height+n+1:,:,level) = czero
    call psb_c_qr_factor(merge_factors(:,:,level), merge_tau(:,level), root_r, info)
    if (info /= psb_success_) then
      call psb_errpush(info, name, a_err='psb_c_qr_factor')
      goto 9999
    end if
  end do

  ! Check the same R on every rank before starting the downward sweep.
  call psb_bcast(ctxt, root_r)
  call psb_c_qr_check_rank(root_r, info, complete_)
  if (info /= psb_success_) then
    if (info == psb_err_invalid_mvect_state_) then
      call psb_errpush(info, name, a_err='Rank-deficient or nonfinite R')
    else
      call psb_errpush(info, name, a_err='psb_c_qr_check_rank')
    end if
    goto 9999
  end if

  ! Apply the implicit tree Q to the first n columns of the identity.
  weight = czero
  do i = 1, n
    weight(i,i) = cone
  end do
  do level = levels, 1, -1
    mask = ibset(0_psb_mpk_,level-1)
    if (iand(me,mask-1) /= 0) cycle
    partner = ieor(me,mask)
    if (partner >= np) cycle
    if (btest(me,level-1)) then
      call psb_rcv(ctxt,weight,partner)
    else
      children = czero
      children(1:n,:) = weight
      call psb_c_qr_apply(merge_factors(:,:,level), merge_tau(:,level), children, info)
      if (info /= psb_success_) then
        call psb_errpush(info, name, a_err='psb_c_qr_apply')
        goto 9999
      end if
      height = left_rows(level)
      weight(1:height,:) = children(1:height,:)
      if (height < n) weight(height+1:,:) = czero
      call psb_snd(ctxt,children(height+1:height+n,:),partner)
    end if
  end do

  local_q = czero
  local_q(1:n,:) = weight
  call psb_c_qr_apply(factor, tau, local_q, info)
  if (info /= psb_success_) then
    call psb_errpush(info, name, a_err='psb_c_qr_apply')
    goto 9999
  end if

  ! Refresh replicated owned rows and halo rows before committing the new data.
  q = czero
  q(rows,:) = local_q(1:size(rows),:)
  if (desc%is_repl()) then
    call psb_bcast(ctxt,q)
  else
    if (limits(8) /= 0) then
      call psb_halo(q,desc,info,data=psb_comm_mov_,work=work)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_halo')
        goto 9999
      end if
    end if
    if (limits(9) /= 0) then
      call psb_halo(q,desc,info,work=work)
      if (info /= psb_success_) then
        info = psb_err_from_subroutine_
        call psb_errpush(info, name, a_err='psb_halo')
        goto 9999
      end if
    end if
  end if
  call x%set(q)
  r(1:n,1:n) = root_r

9000 call psb_erractionrestore(err_act)
  return

9999 call psb_error_handler(ctxt, err_act)
  return
end subroutine psb_cgeqr_work
