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
! package: psb_i_vect_mod
!
! This module contains the definition of the psb_i_vect type which
! is the outer container for dense vectors.
! Therefore all methods simply invoke the corresponding methods of the
! inner component.
!
submodule (psb_i_vect_mod) psb_i_vect_impl
  use psi_serial_mod
  use psb_realloc_mod
contains
  module function i_vect_get_dupl(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_dupl()
    else
      res = psb_dupl_null_
    end if
  end function i_vect_get_dupl

  module subroutine i_vect_set_dupl(x, val)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(allocated(x%v)) then 
      if(present(val)) then
        call x%v%set_dupl(val)
      else
        call x%v%set_dupl(psb_dupl_def_)
      end if
    end if
  end subroutine i_vect_set_dupl

  module function i_vect_get_ncfs(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_ncfs()
    else
      res = 0
    end if
  end function i_vect_get_ncfs

  module subroutine i_vect_set_ncfs(x, val)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(allocated(x%v)) then 
      if(present(val)) then
        call x%v%set_ncfs(val)
      else
        call x%v%set_ncfs(izero)
      end if
    end if
  end subroutine i_vect_set_ncfs

  module function i_vect_get_state(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_state()
    else
      res = psb_vect_null_
    end if
  end function i_vect_get_state

  module function i_vect_is_null(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_null_)
  end function i_vect_is_null

  module function i_vect_is_bld(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_bld_)
  end function i_vect_is_bld

  module function i_vect_is_upd(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_upd_)
  end function i_vect_is_upd

  module function i_vect_is_asb(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_asb_)
  end function i_vect_is_asb

  module subroutine i_vect_set_state(n, x)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_state(n)
  end subroutine i_vect_set_state

  module subroutine i_vect_set_null(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_null_)
  end subroutine i_vect_set_null

  module subroutine i_vect_set_bld(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_bld_)
  end subroutine i_vect_set_bld

  module subroutine i_vect_set_upd(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_upd_)
  end subroutine i_vect_set_upd

  module subroutine i_vect_set_asb(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_asb_)
  end subroutine i_vect_set_asb

  module function i_vect_get_nrmv(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%nrmv
  end function i_vect_get_nrmv

  module subroutine i_vect_set_nrmv(x, val)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: val

    x%nrmv = val
  end subroutine i_vect_set_nrmv

  module function i_vect_is_remote_build(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    logical :: res

    res = (x%remote_build == psb_matbld_remote_)
  end function i_vect_is_remote_build

  module subroutine i_vect_set_remote_build(x, val)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine i_vect_set_remote_build
        
  module subroutine psb_i_set_vect_default(v)
    implicit none
    class(psb_i_base_vect_type), intent(in) :: v

    if(allocated(psb_i_base_vect_default)) deallocate(psb_i_base_vect_default)
    allocate(psb_i_base_vect_default, mold = v)
  end subroutine psb_i_set_vect_default

  module function psb_i_get_vect_default(v) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: v
    class(psb_i_base_vect_type), pointer :: res

    res => psb_i_get_base_vect_default()
  end function psb_i_get_vect_default

  module subroutine psb_i_clear_vect_default()
    implicit none
    if(allocated(psb_i_base_vect_default)) deallocate(psb_i_base_vect_default)
  end subroutine psb_i_clear_vect_default

  module function psb_i_get_base_vect_default() result(res)
    implicit none
    class(psb_i_base_vect_type), pointer :: res

    if(.not. allocated(psb_i_base_vect_default)) &
      & allocate(psb_i_base_vect_type :: psb_i_base_vect_default)

    res => psb_i_base_vect_default
  end function psb_i_get_base_vect_default

  module subroutine i_vect_clone(x, y, info)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    call y%free(info)
    !
    ! Using sourced allocation here creates
    ! problems with handling of memory allocated
    ! elsewhere (e.g. accelerators), hence delegation
    ! to %bld method
    ! 
    if((info == psb_success_) .and. allocated(x%v)) call y%bld(x%get_vect(), mold = x%v)
  end subroutine i_vect_clone

  module subroutine i_vect_bld_x(x, invect, mold, scratch)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)            :: invect(:)
    class(psb_i_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional                     :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    info = psb_success_
    if(allocated(x%v)) call x%free(info)

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_i_get_base_vect_default())
    endif

    if(info == psb_success_) call x%v%bld(invect, scratch = scratch_)
  end subroutine i_vect_bld_x

  module subroutine i_vect_bld_mn(x, n, mold, scratch)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_mpk_), intent(in)         :: n
    class(psb_i_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional                     :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info
    class(psb_i_base_vect_type), pointer :: mld

    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    info = psb_success_
    if(allocated(x%v)) call x%free(info)

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_i_get_base_vect_default())
    endif
    if(info == psb_success_) call x%v%bld(n, scratch = scratch_)
  end subroutine i_vect_bld_mn

  module subroutine i_vect_bld_en(x, n, mold, scratch)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_epk_), intent(in)         :: n
    class(psb_i_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional                     :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    info = psb_success_
    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    if(allocated(x%v)) call x%free(info)

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_i_get_base_vect_default())
    endif
    if(info == psb_success_) call x%v%bld(n, scratch = scratch_)
  end subroutine i_vect_bld_en

  module function i_vect_get_vect(x, n) result(res)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), optional :: n
    integer(psb_ipk_), allocatable :: res(:)

    integer(psb_ipk_) :: info

    if(allocated(x%v)) res = x%v%get_vect(n)
  end function i_vect_get_vect

  module subroutine i_vect_set_scal(x, val, first, last)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)            :: val
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, first, last)
  end subroutine i_vect_set_scal

  module subroutine i_vect_set_vect(x, val, first, last)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)            :: val(:)
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, first, last)
  end subroutine i_vect_set_vect

  module subroutine i_vect_check_addr(x)
    class(psb_i_vect_type), intent(inout) :: x

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%check_addr()
  end subroutine i_vect_check_addr

  module function i_vect_get_nrows(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_nrows()
  end function i_vect_get_nrows

  module function i_vect_sizeof(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    integer(psb_epk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%sizeof()
  end function i_vect_sizeof

  module function i_vect_get_fmt(x) result(res)
    implicit none
    class(psb_i_vect_type), intent(in) :: x
    character(len=5) :: res

    res = 'NULL'
    if(allocated(x%v)) res = x%v%get_fmt()
  end function i_vect_get_fmt

  module subroutine i_vect_all(n, x, info, mold)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    class(psb_i_base_vect_type), intent(in), optional :: mold

    if(allocated(x%v)) call x%free(info)

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(psb_i_base_vect_type :: x%v, stat = info)
    endif
    if(info == psb_success_) then
      call x%v%all(n, info)
    else
      info = psb_err_alloc_dealloc_
    end if
    call x%set_bld()
  end subroutine i_vect_all

  module subroutine i_vect_reinit(x, info, clear)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)      :: info
    logical, intent(in), optional       :: clear

    if(allocated(x%v)) call x%v%reinit(info, clear)
    call x%set_upd()
  end subroutine i_vect_reinit
 
  module subroutine i_vect_reall(n, x, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(.not. allocated(x%v)) call x%all(n, info)
    if(info == psb_success_) call x%asb(n, info)
  end subroutine i_vect_reall

  module subroutine i_vect_zero(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%zero()
  end subroutine i_vect_zero

  module subroutine i_vect_asb(n, x, info, scratch)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    logical, intent(in), optional :: scratch

    if(allocated(x%v)) then
      call x%v%asb(n, info, scratch = scratch)
      call x%set_asb()
    end if
  end subroutine i_vect_asb

  module subroutine i_vect_gthab(n, idx, alpha, x, beta, y)
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    integer(psb_ipk_)    :: alpha, beta, y(:)
    class(psb_i_vect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, alpha, beta, y)
  end subroutine i_vect_gthab

  module subroutine i_vect_gthzv(n, idx, x, y)
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    class(psb_i_vect_type)  :: x
    integer(psb_ipk_)          :: y(:)

    if(allocated(x%v)) call x%v%gth(n, idx, y)
  end subroutine i_vect_gthzv

  module subroutine i_vect_sctb(n, idx, x, beta, y)
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    integer(psb_ipk_)          :: beta, x(:)
    class(psb_i_vect_type)  :: y

    if(allocated(y%v)) call y%v%sct(n, idx, x, beta)
  end subroutine i_vect_sctb

  module subroutine i_vect_free(x, info)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(x%v)) then
      call x%v%free(info)
      if(info == psb_success_) deallocate(x%v, stat = info)
    end if
  end subroutine i_vect_free

  module subroutine i_vect_ins_a(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n, maxr
    integer(psb_ipk_), intent(in)         :: irl(:)
    integer(psb_ipk_), intent(in)            :: val(:)
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl, val, dupl, maxr, info)
  end subroutine i_vect_ins_a

  module subroutine i_vect_ins_v(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n, maxr
    class(psb_i_vect_type), intent(inout) :: irl
    class(psb_i_vect_type), intent(inout) :: val
    class(psb_i_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. (allocated(x%v) .and. allocated(irl%v) .and. allocated(val%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl%v, val%v, dupl, maxr, info)
  end subroutine i_vect_ins_v

  module subroutine i_vect_cnv(x, mold)
    class(psb_i_vect_type), intent(inout) :: x
    class(psb_i_base_vect_type), intent(in), optional :: mold

    class(psb_i_base_vect_type), allocatable :: tmp
    integer(psb_ipk_) :: info

    info = psb_success_
    if(present(mold)) then
      allocate(tmp, stat = info, mold = mold)
    else
      allocate(tmp, stat = info, mold = psb_i_get_base_vect_default())
    end if
    
    if(allocated(x%v)) then
      if(allocated(x%v%v)) then 
        call x%v%sync()
        if(info == psb_success_) call tmp%bld(x%v%v)
        call x%v%base_cpy(tmp)
        call x%v%free(info)
      endif
    end if
    call move_alloc(tmp, x%v)
  end subroutine i_vect_cnv

  module subroutine i_vect_sync(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%sync()
  end subroutine i_vect_sync

  module subroutine i_vect_set_sync(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_sync()
  end subroutine i_vect_set_sync

  module subroutine i_vect_set_host(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_host()
  end subroutine i_vect_set_host

  module subroutine i_vect_set_dev(x)
    implicit none
    class(psb_i_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_dev()
  end subroutine i_vect_set_dev

  module function i_vect_is_sync(x) result(res)
    implicit none
    logical :: res
    class(psb_i_vect_type), intent(inout) :: x

    res = .true.
    if(allocated(x%v)) res = x%v%is_sync()
  end function i_vect_is_sync

  module function i_vect_is_host(x) result(res)
    implicit none
    logical :: res
    class(psb_i_vect_type), intent(inout) :: x

    res = .true.
    if(allocated(x%v)) res = x%v%is_host()
  end function i_vect_is_host

  module function i_vect_is_dev(x) result(res)
    implicit none
    logical :: res
    class(psb_i_vect_type), intent(inout) :: x

    res = .false.
    if(allocated(x%v)) res = x%v%is_dev()
  end function i_vect_is_dev



end submodule psb_i_vect_impl


submodule (psb_i_multivect_mod) psb_i_multivect_impl
  use psi_serial_mod
  use psb_realloc_mod
  use psb_i_vect_mod
contains

  module subroutine psb_i_swap_multivect(x, y, info)
    implicit none
    class(psb_i_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)             :: info

    type(psb_i_multivect_type) :: tmp

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    call move_alloc(x%v, tmp%v)
    call move_alloc(y%v, x%v)
    call move_alloc(tmp%v, y%v)
    if(x%is_remote_build() .or. y%is_remote_build()) then
      call move_alloc(x%rmidx, tmp%rmidx)
      call move_alloc(y%rmidx, x%rmidx)
      call move_alloc(tmp%rmidx, y%rmidx)
      call move_alloc(x%rmtv, tmp%rmtv)
      call move_alloc(y%rmtv, x%rmtv)
      call move_alloc(tmp%rmtv, y%rmtv)
      tmp%nrmv = x%nrmv
      x%nrmv = y%nrmv
      y%nrmv = tmp%nrmv
      tmp%remote_build = x%remote_build
      x%remote_build = y%remote_build
      y%remote_build = tmp%remote_build
    end if
    info = psb_success_
  end subroutine psb_i_swap_multivect

  module function i_mvect_is_remote_build(x) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: x
    logical :: res
    
    res = (x%remote_build == psb_matbld_remote_)
  end function i_mvect_is_remote_build

  module subroutine i_mvect_set_remote_build(x, val)
    implicit none
    class(psb_i_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine i_mvect_set_remote_build

  module function i_mvect_get_nrmv(x) result(res)
    class(psb_i_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%nrmv
  end function i_mvect_get_nrmv

  module subroutine i_mvect_set_nrmv(x, val)
    class(psb_i_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: val

    x%nrmv = val
  end subroutine i_mvect_set_nrmv

  module subroutine psb_i_set_multivect_default(v)
    implicit none
    class(psb_i_base_multivect_type), intent(in) :: v

    if(allocated(psb_i_base_multivect_default)) then
      deallocate(psb_i_base_multivect_default)
    end if
    allocate(psb_i_base_multivect_default, mold = v)
  end subroutine psb_i_set_multivect_default

  module function psb_i_get_multivect_default(v) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: v
    class(psb_i_base_multivect_type), pointer :: res

    res => psb_i_get_base_multivect_default()
  end function psb_i_get_multivect_default

  module function psb_i_get_base_multivect_default() result(res)
    implicit none
    class(psb_i_base_multivect_type), pointer :: res

    if(.not. allocated(psb_i_base_multivect_default)) then
      allocate(psb_i_base_multivect_type :: psb_i_base_multivect_default)
    end if

    res => psb_i_base_multivect_default
  end function psb_i_get_base_multivect_default

  module subroutine i_mvect_clone(x, y, info)
    implicit none
    class(psb_i_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(out)                :: info

    call y%free(info)
    if(info /= psb_success_ .or. .not.allocated(x%v)) return
    allocate(y%v, mold=x%v, stat=info)
    if(info /= psb_success_) then
      info = psb_err_alloc_dealloc_
      return
    end if
    call x%sync()
    call x%v%base_cpy(y%v)
    if(x%is_remote_build()) then
      allocate(y%rmidx(x%nrmv),y%rmtv(x%nrmv,x%get_ncols()),stat=info)
      if(info /= psb_success_) then
        info = psb_err_alloc_dealloc_
        return
      end if
      y%rmidx(:) = x%rmidx(1:x%nrmv)
      y%rmtv(:,:) = x%rmtv(1:x%nrmv,:)
      call y%set_remote_build()
      call y%set_nrmv(x%nrmv)
    end if
  end subroutine i_mvect_clone

  module subroutine i_mvect_bld_x(x, invect, mold)
    class(psb_i_multivect_type), intent(out)  :: x
    integer(psb_ipk_), intent(in)                :: invect(:, :)
    class(psb_i_base_multivect_type), intent(in), optional :: mold

    integer(psb_ipk_) :: info
    info = psb_success_

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_i_get_base_multivect_default())
    endif

    if(info == psb_success_) call x%v%bld(invect)
  end subroutine i_mvect_bld_x

  module subroutine i_mvect_bld_n(x, m, n, mold, scratch)
    class(psb_i_multivect_type), intent(out)  :: x
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_i_base_multivect_type), intent(in), optional  :: mold
    logical, intent(in), optional                           :: scratch

    integer(psb_ipk_) :: info
    info = psb_success_

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_i_get_base_multivect_default())
    endif

    if(info == psb_success_) call x%v%bld(m, n, scratch = scratch)
  end subroutine i_mvect_bld_n

  module function i_mvect_get_vect(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), allocatable                 :: res(:, :)
    integer(psb_ipk_) :: info

    if(allocated(x%v)) then
      res = x%v%get_vect()
    end if
  end function i_mvect_get_vect

  module subroutine i_mvect_set_scal(x, val, rfirst, rlast)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)                  :: val
    integer(psb_ipk_), optional :: rfirst, rlast

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, rfirst, rlast)
  end subroutine i_mvect_set_scal

  module subroutine i_mvect_set_vect(x, val)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)                  :: val(:, :)

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val)
  end subroutine i_mvect_set_vect


  module function i_mvect_get_nrows(x) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_nrows()
  end function i_mvect_get_nrows

  module function i_mvect_get_ncols(x) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_ncols()
  end function i_mvect_get_ncols

  module function i_mvect_sizeof(x) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: x
    integer(psb_epk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%sizeof()
  end function i_mvect_sizeof

  module function i_mvect_get_fmt(x) result(res)
    implicit none
    class(psb_i_multivect_type), intent(in) :: x
    character(len=5) :: res

    res = 'NULL'
    if(allocated(x%v)) res = x%v%get_fmt()
  end function i_mvect_get_fmt

  module subroutine i_mvect_all(m, n, x, info, mold)
    implicit none
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_i_multivect_type), intent(out)  :: x
    integer(psb_ipk_), intent(out)            :: info
    class(psb_i_base_multivect_type), intent(in), optional :: mold

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(psb_i_base_multivect_type :: x%v, stat = info)
    endif
    if(info == psb_success_) then
      call x%v%all(m, n, info)
    else
      info = psb_err_alloc_dealloc_
    end if
    call x%set_bld()
  end subroutine i_mvect_all

  module subroutine i_mvect_reall(m, n, x, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(.not. allocated(x%v)) call x%all(m, n, info)
    if(info == psb_success_) call x%asb(m, n, info)
  end subroutine i_mvect_reall

  module subroutine i_mvect_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%zero()
  end subroutine i_mvect_zero

  module subroutine i_mvect_asb(m, n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    if(allocated(x%v)) then
      call x%v%asb(m, n, info)
      if(info == psb_success_) call x%set_asb()
    end if
  end subroutine i_mvect_asb

  module subroutine i_mvect_sync(x)
    implicit none
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%sync()
  end subroutine i_mvect_sync

  module subroutine i_mvect_gthab(n, idx, alpha, x, beta, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    integer(psb_ipk_)              :: alpha, beta, y(:)
    class(psb_i_multivect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, alpha, beta, y)
  end subroutine i_mvect_gthab

  module subroutine i_mvect_gthzv(n, idx, x, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    integer(psb_ipk_)              :: y(:)
    class(psb_i_multivect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, y)
  end subroutine i_mvect_gthzv

  module subroutine i_mvect_gthzv_x(i, n, idx, x, y)
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_i_multivect_type) :: x
    integer(psb_ipk_)              :: y(:)

    if(allocated(x%v)) call x%v%gth(i, n, idx, y)
  end subroutine i_mvect_gthzv_x

  module subroutine i_mvect_sctb(n, idx, x, beta, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    integer(psb_ipk_)              :: beta, x(:)
    class(psb_i_multivect_type) :: y

    if(allocated(y%v)) call y%v%sct(n, idx, x, beta)
  end subroutine i_mvect_sctb

  module subroutine i_mvect_sctb_x(i, n, idx, x, beta, y)
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    integer(psb_ipk_)              :: beta, x(:)
    class(psb_i_multivect_type) :: y

    if(allocated(y%v)) call y%v%sct(i, n, idx, x, beta)
  end subroutine i_mvect_sctb_x

  module subroutine i_mvect_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(allocated(x%v)) then
      call x%v%free(info)
      if(info == psb_success_) deallocate(x%v, stat = info)
    end if
    if(allocated(x%rmidx)) deallocate(x%rmidx)
    if(allocated(x%rmtv)) deallocate(x%rmtv)
    call x%set_nrmv(izero)
    call x%set_remote_build(psb_matbld_noremote_)
  end subroutine i_mvect_free
  
  module subroutine i_mvect_reinit(x, info)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(allocated(x%v)) call x%v%reinit(info)
    if(info == psb_success_) then
      call x%set_nrmv(izero)
      call x%set_upd()
    end if
  end subroutine i_mvect_reinit

  module subroutine i_mvect_set_ncfs(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_ncfs(n)
  end subroutine i_mvect_set_ncfs

  module function i_mvect_get_ncfs(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) res = x%v%get_ncfs()
  end function i_mvect_get_ncfs

  module subroutine i_mvect_set_dupl(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_dupl(n)
  end subroutine i_mvect_set_dupl

  module function i_mvect_get_dupl(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    res = psb_dupl_null_
    if(allocated(x%v)) res = x%v%get_dupl()
  end function i_mvect_get_dupl

  module subroutine i_mvect_set_state(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_state(n)
  end subroutine i_mvect_set_state

  module function i_mvect_get_state(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) res = x%v%get_state()
  end function i_mvect_get_state

  module subroutine i_mvect_set_null(x)
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_null()
  end subroutine i_mvect_set_null

  module function i_mvect_is_null(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_null()
  end function i_mvect_is_null

  module subroutine i_mvect_set_bld(x)
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_bld()
  end subroutine i_mvect_set_bld

  module function i_mvect_is_bld(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_bld()
  end function i_mvect_is_bld

  module subroutine i_mvect_set_upd(x)
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_upd()
  end subroutine i_mvect_set_upd

  module function i_mvect_is_upd(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_upd()
  end function i_mvect_is_upd

  module subroutine i_mvect_set_asb(x)
    class(psb_i_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_asb()
  end subroutine i_mvect_set_asb

  module function i_mvect_is_asb(x) result(res)
    class(psb_i_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_asb()
  end function i_mvect_is_asb

  module subroutine i_mvect_ins(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: n, maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    integer(psb_ipk_), intent(in)                  :: val(:, :)
    class(psb_i_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl, val, dupl, maxr, info)
  end subroutine i_mvect_ins

  module subroutine i_mvect_cnv(x, mold)
    use psb_error_mod, only : psb_errpush, psb_errstatus_fatal
    class(psb_i_multivect_type), intent(inout)  :: x
    class(psb_i_base_multivect_type), intent(in), optional :: mold

    class(psb_i_base_multivect_type), allocatable :: tmp
    integer(psb_ipk_) :: info

    if(present(mold)) then
      allocate(tmp, stat = info, mold = mold)
    else
      allocate(tmp, stat = info, mold = psb_i_get_base_multivect_default())
    endif
    if(info /= psb_success_) then
      call psb_errpush(psb_err_alloc_dealloc_, 'i_mvect_cnv')
      return
    end if

    if(allocated(x%v)) then
      call x%v%sync()
      call x%v%base_cpy(tmp)
      if(psb_errstatus_fatal()) return
      call x%v%free(info)
    end if

    call move_alloc(tmp, x%v)
  end subroutine i_mvect_cnv

end submodule psb_i_multivect_impl
