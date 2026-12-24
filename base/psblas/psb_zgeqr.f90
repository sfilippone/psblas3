! Distributed thin Householder QR for a row-distributed multivector.
subroutine psb_zgeqr(x, r, desc, info, complete)
  use psb_base_mod, psb_protect_name => psb_zgeqr
  use psb_z_base_multivect_mod, only : psb_z_qr_factor, psb_z_qr_apply, psb_z_qr_check_rank
  implicit none
  type(psb_z_multivect_type), intent(inout) :: x
  complex(psb_dpk_), intent(inout) :: r(:,:)
  type(psb_desc_type), intent(in) :: desc
  integer(psb_ipk_), intent(out) :: info
  logical, optional, intent(in) :: complete

  type(psb_ctxt_type) :: ctxt
  integer(psb_mpk_) :: me, np, mask, partner, level, levels
  integer(psb_ipk_) :: n, limits_min(4), limits_max(4), nr, nc, m, i, stage_info
  integer(psb_ipk_) :: left_rows(bit_size(0_psb_mpk_)), height, right_height
  logical :: complete_
  integer(psb_ipk_), allocatable :: rows(:)
  logical, allocatable :: owned(:)
  complex(psb_dpk_), allocatable :: factor(:,:), tau(:), root_r(:,:), other_r(:,:), &
    merge_factors(:,:,:), merge_tau(:,:), weight(:,:), children(:,:), local_q(:,:), q(:,:)

  ctxt = desc%get_context()
  call psb_info(ctxt, me, np)
  info = psb_err_context_error_
  if (me < 0 .or. np < 1) return
  info = psb_success_
  if (.not. desc%is_asb()) info = psb_err_invalid_cd_state_
  if (.not. x%is_asb()) info = psb_err_invalid_mvect_state_
  call psb_max(ctxt, info)
  if (info /= psb_success_) return

  n = x%get_ncols()
  nr = desc%get_local_rows()
  nc = desc%get_local_cols()
  complete_ = .false.
  if (present(complete)) complete_ = complete

  allocate(owned(nr), stat=info)
  if (info /= psb_success_) info = psb_err_alloc_dealloc_
  if (nr < 0 .or. nc < nr .or. x%get_nrows() < nc) info = psb_err_invalid_mvect_size_
  call psb_max(ctxt, info)
  if (info /= psb_success_) return
  owned = .true.
  if (desc%is_repl()) then
    owned = (me == psb_root_)
  else if (allocated(desc%ovrlap_elem)) then
    do i = 1, size(desc%ovrlap_elem,1,kind=psb_ipk_)
      if (me /= desc%ovrlap_elem(i,3)) owned(desc%ovrlap_elem(i,1)) = .false.
    end do
  end if

  height = count(owned,kind=psb_ipk_)
  limits_min = [n,merge(1_psb_ipk_,0_psb_ipk_,x%v%has_device_qr()), &
    merge(1_psb_ipk_,0_psb_ipk_,complete_),height]
  limits_max = limits_min
  call psb_min(ctxt, limits_min)
  call psb_max(ctxt, limits_max)
  if (limits_min(1) /= limits_max(1) .or. n < 0 .or. n > desc%get_global_rows() .or. &
      size(r,1,kind=psb_ipk_) < n .or. size(r,2,kind=psb_ipk_) < n) info = psb_err_invalid_mvect_size_
  ! LAPACK dimensions and the MPI count of an R block use the MPI integer kind.
  if (int(n,psb_epk_)*int(n,psb_epk_) > huge(0_psb_mpk_) .or. nr > huge(0_psb_mpk_)) &
    info = psb_err_invalid_mvect_size_
  if (any(limits_min(2:3) /= limits_max(2:3))) info = psb_err_invalid_mvect_state_
  call psb_max(ctxt, info)
  if (info /= psb_success_ .or. n == 0) return

  ! At a short panel, a Householder completion can select a padded row.
  ! Keep physical rows first at each merge, then undo the same permutation
  ! on descent. Only the short-panel case needs to exchange subtree heights.
  levels = bit_size(np) - leadz(np-1)
  left_rows = n
  if (complete_ .and. limits_min(4) < n) then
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
    if (me == psb_root_ .and. height < n) info = psb_err_invalid_mvect_size_
    call psb_max(ctxt, info)
    if (info /= psb_success_) return
  end if

  allocate(rows(count(owned,kind=psb_ipk_)), stat=info)
  if (info /= psb_success_) info = psb_err_alloc_dealloc_
  if (limits_min(2) /= 0) then
    call psb_max(ctxt, info)
    if (info /= psb_success_) return
    rows = pack([(i,i=1,nr)],owned)
    call x%v%device_qr(rows, r(1:n,1:n), desc, info, complete_, left_rows(1:levels))
    return
  end if

  m = max(n,count(owned,kind=psb_ipk_))
  if (info == psb_success_) allocate(factor(m,n), tau(n), root_r(n,n), other_r(n,n), &
    merge_factors(2*n,n,levels), merge_tau(n,levels), weight(n,n), children(2*n,n), &
    local_q(m,n), q(nc,n), stat=info)
  if (info /= psb_success_) info = psb_err_alloc_dealloc_
  call psb_max(ctxt, info)
  if (info /= psb_success_) return
  rows = pack([(i,i=1,nr)],owned)
  call x%qr_factor_local(rows, factor, tau, root_r, info)
  call psb_max(ctxt, info)
  if (info /= psb_success_) return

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
    if (height < n) merge_factors(height+n+1:,:,level) = zzero
    if (info == psb_success_) then
      call psb_z_qr_factor(merge_factors(:,:,level), merge_tau(:,level), root_r, info)
    end if
    if (info /= psb_success_) root_r = zzero
  end do
  if (me == psb_root_ .and. info == psb_success_) call psb_z_qr_check_rank(root_r, info, complete_)
  call psb_max(ctxt, info)
  if (info /= psb_success_) return
  call psb_bcast(ctxt, root_r)

  ! Apply the implicit tree Q to the first n columns of the identity.
  weight = zzero
  do i = 1, n
    weight(i,i) = zone
  end do
  do level = levels, 1, -1
    mask = ibset(0_psb_mpk_,level-1)
    if (iand(me,mask-1) /= 0) cycle
    partner = ieor(me,mask)
    if (partner >= np) cycle
    if (btest(me,level-1)) then
      call psb_rcv(ctxt,weight,partner)
    else
      children = zzero
      children(1:n,:) = weight
      if (info == psb_success_) then
        call psb_z_qr_apply(merge_factors(:,:,level), merge_tau(:,level), children, stage_info)
        info = max(info,stage_info)
      end if
      if (info /= psb_success_) children = zzero
      height = left_rows(level)
      weight(1:height,:) = children(1:height,:)
      if (height < n) weight(height+1:,:) = zzero
      call psb_snd(ctxt,children(height+1:height+n,:),partner)
    end if
  end do

  if (info == psb_success_) then
    local_q = zzero
    local_q(1:n,:) = weight
    call psb_z_qr_apply(factor, tau, local_q, info)
  end if
  call psb_max(ctxt, info)
  if (info /= psb_success_) return

  ! Refresh replicated owned rows and halo rows before committing the new data.
  q = zzero
  q(rows,:) = local_q(1:size(rows),:)
  if (desc%is_repl()) then
    call psb_bcast(ctxt,q)
  else
    call psb_halo(q,desc,info,data=psb_comm_mov_)
    call psb_max(ctxt, info)
    if (info /= psb_success_) return
    call psb_halo(q,desc,info)
    call psb_max(ctxt, info)
    if (info /= psb_success_) return
  end if
  call x%set(q)
  r(1:n,1:n) = root_r
end subroutine psb_zgeqr
