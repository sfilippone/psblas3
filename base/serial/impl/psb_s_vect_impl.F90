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
! package: psb_s_vect_mod
!
! This module contains the definition of the psb_s_vect type which
! is the outer container for dense vectors.
! Therefore all methods simply invoke the corresponding methods of the
! inner component.
!
submodule (psb_s_vect_mod) psb_s_vect_impl
  use psi_serial_mod
  use psb_realloc_mod
contains
  module function s_vect_get_dupl(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_dupl()
    else
      res = psb_dupl_null_
    end if
  end function s_vect_get_dupl

  module subroutine s_vect_set_dupl(x, val)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(allocated(x%v)) then 
      if(present(val)) then
        call x%v%set_dupl(val)
      else
        call x%v%set_dupl(psb_dupl_def_)
      end if
    end if
  end subroutine s_vect_set_dupl

  module function s_vect_get_ncfs(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_ncfs()
    else
      res = 0
    end if
  end function s_vect_get_ncfs

  module subroutine s_vect_set_ncfs(x, val)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(allocated(x%v)) then 
      if(present(val)) then
        call x%v%set_ncfs(val)
      else
        call x%v%set_ncfs(izero)
      end if
    end if
  end subroutine s_vect_set_ncfs

  module function s_vect_get_state(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) then 
      res = x%v%get_state()
    else
      res = psb_vect_null_
    end if
  end function s_vect_get_state

  module function s_vect_is_null(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_null_)
  end function s_vect_is_null

  module function s_vect_is_bld(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_bld_)
  end function s_vect_is_bld

  module function s_vect_is_upd(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_upd_)
  end function s_vect_is_upd

  module function s_vect_is_asb(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    logical :: res

    res = (x%get_state() == psb_vect_asb_)
  end function s_vect_is_asb

  module subroutine s_vect_set_state(n, x)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_state(n)
  end subroutine s_vect_set_state

  module subroutine s_vect_set_null(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_null_)
  end subroutine s_vect_set_null

  module subroutine s_vect_set_bld(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_bld_)
  end subroutine s_vect_set_bld

  module subroutine s_vect_set_upd(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_upd_)
  end subroutine s_vect_set_upd

  module subroutine s_vect_set_asb(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_asb_)
  end subroutine s_vect_set_asb

  module function s_vect_get_nrmv(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%nrmv
  end function s_vect_get_nrmv

  module subroutine s_vect_set_nrmv(x, val)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: val

    x%nrmv = val
  end subroutine s_vect_set_nrmv

  module function s_vect_is_remote_build(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    logical :: res

    res = (x%remote_build == psb_matbld_remote_)
  end function s_vect_is_remote_build

  module subroutine s_vect_set_remote_build(x, val)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine s_vect_set_remote_build
        
  module subroutine psb_s_set_vect_default(v)
    implicit none
    class(psb_s_base_vect_type), intent(in) :: v

    if(allocated(psb_s_base_vect_default)) deallocate(psb_s_base_vect_default)
    allocate(psb_s_base_vect_default, mold = v)
  end subroutine psb_s_set_vect_default

  module function psb_s_get_vect_default(v) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: v
    class(psb_s_base_vect_type), pointer :: res

    res => psb_s_get_base_vect_default()
  end function psb_s_get_vect_default

  module subroutine psb_s_clear_vect_default()
    implicit none
    if(allocated(psb_s_base_vect_default)) deallocate(psb_s_base_vect_default)
  end subroutine psb_s_clear_vect_default

  module function psb_s_get_base_vect_default() result(res)
    implicit none
    class(psb_s_base_vect_type), pointer :: res

    if(.not. allocated(psb_s_base_vect_default)) &
      & allocate(psb_s_base_vect_type :: psb_s_base_vect_default)

    res => psb_s_base_vect_default
  end function psb_s_get_base_vect_default

  module subroutine s_vect_clone(x, y, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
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
  end subroutine s_vect_clone

  module subroutine s_vect_bld_x(x, invect, mold, scratch)
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)            :: invect(:)
    class(psb_s_base_vect_type), intent(in), optional :: mold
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
      allocate(x%v, stat = info, mold = psb_s_get_base_vect_default())
    endif

    if(info == psb_success_) call x%v%bld(invect, scratch = scratch_)
  end subroutine s_vect_bld_x

  module subroutine s_vect_bld_mn(x, n, mold, scratch)
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_mpk_), intent(in)         :: n
    class(psb_s_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional                     :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info
    class(psb_s_base_vect_type), pointer :: mld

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
      allocate(x%v, stat = info, mold = psb_s_get_base_vect_default())
    endif
    if(info == psb_success_) call x%v%bld(n, scratch = scratch_)
  end subroutine s_vect_bld_mn

  module subroutine s_vect_bld_en(x, n, mold, scratch)
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_epk_), intent(in)         :: n
    class(psb_s_base_vect_type), intent(in), optional :: mold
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
      allocate(x%v, stat = info, mold = psb_s_get_base_vect_default())
    endif
    if(info == psb_success_) call x%v%bld(n, scratch = scratch_)
  end subroutine s_vect_bld_en

  module function s_vect_get_vect(x, n) result(res)
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), optional :: n
    real(psb_spk_), allocatable :: res(:)

    integer(psb_ipk_) :: info

    if(allocated(x%v)) res = x%v%get_vect(n)
  end function s_vect_get_vect

  module subroutine s_vect_set_scal(x, val, first, last)
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)            :: val
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, first, last)
  end subroutine s_vect_set_scal

  module subroutine s_vect_set_vect(x, val, first, last)
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)            :: val(:)
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, first, last)
  end subroutine s_vect_set_vect

  module subroutine s_vect_check_addr(x)
    class(psb_s_vect_type), intent(inout) :: x

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%check_addr()
  end subroutine s_vect_check_addr

  module function s_vect_get_nrows(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_nrows()
  end function s_vect_get_nrows

  module function s_vect_sizeof(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    integer(psb_epk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%sizeof()
  end function s_vect_sizeof

  module function s_vect_get_fmt(x) result(res)
    implicit none
    class(psb_s_vect_type), intent(in) :: x
    character(len=5) :: res

    res = 'NULL'
    if(allocated(x%v)) res = x%v%get_fmt()
  end function s_vect_get_fmt

  module subroutine s_vect_all(n, x, info, mold)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    class(psb_s_base_vect_type), intent(in), optional :: mold

    if(allocated(x%v)) call x%free(info)

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(psb_s_base_vect_type :: x%v, stat = info)
    endif
    if(info == psb_success_) then
      call x%v%all(n, info)
    else
      info = psb_err_alloc_dealloc_
    end if
    call x%set_bld()
  end subroutine s_vect_all

  module subroutine s_vect_reinit(x, info, clear)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)      :: info
    logical, intent(in), optional       :: clear

    if(allocated(x%v)) call x%v%reinit(info, clear)
    call x%set_upd()
  end subroutine s_vect_reinit
 
  module subroutine s_vect_reall(n, x, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(.not. allocated(x%v)) call x%all(n, info)
    if(info == psb_success_) call x%asb(n, info)
  end subroutine s_vect_reall

  module subroutine s_vect_zero(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%zero()
  end subroutine s_vect_zero

  module subroutine s_vect_asb(n, x, info, scratch)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    logical, intent(in), optional :: scratch

    if(allocated(x%v)) then
      call x%v%asb(n, info, scratch = scratch)
      call x%set_asb()
    end if
  end subroutine s_vect_asb

  module subroutine s_vect_gthab(n, idx, alpha, x, beta, y)
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    real(psb_spk_)    :: alpha, beta, y(:)
    class(psb_s_vect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, alpha, beta, y)
  end subroutine s_vect_gthab

  module subroutine s_vect_gthzv(n, idx, x, y)
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    class(psb_s_vect_type)  :: x
    real(psb_spk_)          :: y(:)

    if(allocated(x%v)) call x%v%gth(n, idx, y)
  end subroutine s_vect_gthzv

  module subroutine s_vect_sctb(n, idx, x, beta, y)
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    real(psb_spk_)          :: beta, x(:)
    class(psb_s_vect_type)  :: y

    if(allocated(y%v)) call y%v%sct(n, idx, x, beta)
  end subroutine s_vect_sctb

  module subroutine s_vect_free(x, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(x%v)) then
      call x%v%free(info)
      if(info == psb_success_) deallocate(x%v, stat = info)
    end if
  end subroutine s_vect_free

  module subroutine s_vect_ins_a(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n, maxr
    integer(psb_ipk_), intent(in)         :: irl(:)
    real(psb_spk_), intent(in)            :: val(:)
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl, val, dupl, maxr, info)
  end subroutine s_vect_ins_a

  module subroutine s_vect_ins_v(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: n, maxr
    class(psb_i_vect_type), intent(inout) :: irl
    class(psb_s_vect_type), intent(inout) :: val
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. (allocated(x%v) .and. allocated(irl%v) .and. allocated(val%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl%v, val%v, dupl, maxr, info)
  end subroutine s_vect_ins_v

  module subroutine s_vect_cnv(x, mold)
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_base_vect_type), intent(in), optional :: mold

    class(psb_s_base_vect_type), allocatable :: tmp
    integer(psb_ipk_) :: info

    info = psb_success_
    if(present(mold)) then
      allocate(tmp, stat = info, mold = mold)
    else
      allocate(tmp, stat = info, mold = psb_s_get_base_vect_default())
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
  end subroutine s_vect_cnv

  module subroutine s_vect_sync(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%sync()
  end subroutine s_vect_sync

  module subroutine s_vect_set_sync(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_sync()
  end subroutine s_vect_set_sync

  module subroutine s_vect_set_host(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_host()
  end subroutine s_vect_set_host

  module subroutine s_vect_set_dev(x)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%set_dev()
  end subroutine s_vect_set_dev

  module function s_vect_is_sync(x) result(res)
    implicit none
    logical :: res
    class(psb_s_vect_type), intent(inout) :: x

    res = .true.
    if(allocated(x%v)) res = x%v%is_sync()
  end function s_vect_is_sync

  module function s_vect_is_host(x) result(res)
    implicit none
    logical :: res
    class(psb_s_vect_type), intent(inout) :: x

    res = .true.
    if(allocated(x%v)) res = x%v%is_host()
  end function s_vect_is_host

  module function s_vect_is_dev(x) result(res)
    implicit none
    logical :: res
    class(psb_s_vect_type), intent(inout) :: x

    res = .false.
    if(allocated(x%v)) res = x%v%is_dev()
  end function s_vect_is_dev

  module function s_vect_get_entry(x, index) result(res)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: index
    real(psb_spk_) :: res

    res = szero
    if(allocated(x%v)) res = x%v%get_entry(index)
  end function s_vect_get_entry

  module subroutine s_vect_set_entry(x, index, val)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: index
    real(psb_spk_)                        :: val

    if(allocated(x%v)) call x%v%set_entry(index, val)
  end subroutine s_vect_set_entry

  module function s_vect_dot_v(n, x, y) result(res)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(in)           :: n
    real(psb_spk_)  :: res

    res = szero
    if(allocated(x%v) .and. allocated(y%v)) res = x%v%dot(n, y%v)
  end function s_vect_dot_v

  module subroutine s_vect_dot3v(n, x, y1, y2, res, y3)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x, y1, y2
    real(psb_spk_), intent(out)           :: res(:)
    class(psb_s_vect_type), intent(inout), optional :: y3

    res = szero
    if(.not.(allocated(x%v) .and. allocated(y1%v) .and. allocated(y2%v))) return
    if(present(y3)) then
      if(.not. allocated(y3%v)) return
      call x%v%dot3v(n, y1%v, y2%v, res, y3%v)
    else
      call x%v%dot3v(n, y1%v, y2%v, res)
    end if
  end subroutine s_vect_dot3v

  module function s_vect_dot_a(n, x, y) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)            :: y(:)
    real(psb_spk_) :: res

    res = szero
    if(allocated(x%v)) res = x%v%dot_a(n, y)
  end function s_vect_dot_a

  module subroutine s_vect_axpby_v(m, alpha, x, beta, y, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: y
    real(psb_spk_), intent(in)            :: alpha, beta
    integer(psb_ipk_), intent(out)        :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_vect_state_
      return
    endif
    
    call y%v%axpby(m, alpha, x%v, beta, info)
  end subroutine s_vect_axpby_v

  module subroutine s_vect_axpby_v2(m, alpha, x, beta, y, z, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: y
    class(psb_s_vect_type), intent(inout) :: z
    real(psb_spk_), intent(in)            :: alpha, beta
    integer(psb_ipk_), intent(out)        :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_vect_state_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, beta, y%v, info)
  end subroutine s_vect_axpby_v2

  module subroutine s_vect_axpby_a(m, alpha, x, beta, y, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    real(psb_spk_), intent(in)            :: x(:)
    class(psb_s_vect_type), intent(inout) :: y
    real(psb_spk_), intent(in)            :: alpha, beta
    integer(psb_ipk_), intent(out)        :: info

    if(allocated(y%v)) call y%v%axpby(m, alpha, x, beta, info)
  end subroutine s_vect_axpby_a

  module subroutine s_vect_axpby_a2(m, alpha, x, beta, y, z, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    real(psb_spk_), intent(in)            :: x(:)
    real(psb_spk_), intent(in)            :: y(:)
    class(psb_s_vect_type), intent(inout) :: z
    real(psb_spk_), intent(in)            :: alpha, beta
    integer(psb_ipk_), intent(out)        :: info

    if(allocated(z%v)) call z%v%axpby(m, alpha, x, beta, y, info)
  end subroutine s_vect_axpby_a2

  module subroutine s_vect_upd_xyz(m, alpha, beta, gamma, delta, x, y, z, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    real(psb_spk_), intent(in)            :: alpha, beta, gamma, delta
    class(psb_s_vect_type), intent(inout) :: x, y, z
    integer(psb_ipk_), intent(out)        :: info

    if(allocated(z%v)) call z%v%upd_xyz(m, alpha, beta, gamma, delta, x%v, y%v, info)
  end subroutine s_vect_upd_xyz

  module subroutine s_vect_xyzw(m, a, b, c, d, e, f, x, y, z, w, info)
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    real(psb_spk_), intent(in)            :: a, b, c, d, e, f
    class(psb_s_vect_type), intent(inout) :: x, y, z, w
    integer(psb_ipk_), intent(out)        :: info

    if(allocated(w%v)) call w%v%xyzw(m, a, b, c, d, e, f, x%v, y%v, z%v, info)
  end subroutine s_vect_xyzw

  module subroutine s_vect_mlt_v(x, y, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) call y%v%mlt(x%v, info)
  end subroutine s_vect_mlt_v

  module subroutine s_vect_mlt_a(x, y, info)
    implicit none
    real(psb_spk_), intent(in)            :: x(:)
    class(psb_s_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)       :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(y%v)) call y%v%mlt(x, info)
  end subroutine s_vect_mlt_a

  module subroutine s_vect_mlt_a_2(alpha, x, y, beta, z, info)
    implicit none
    real(psb_spk_), intent(in)            :: alpha, beta
    real(psb_spk_), intent(in)            :: x(:), y(:)
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(z%v)) call z%v%mlt(alpha, x, y, beta, info)
  end subroutine s_vect_mlt_a_2

  module subroutine s_vect_mlt_v_2(alpha, x, y, beta, z, info, conjgx, conjgy)
    implicit none
    real(psb_spk_), intent(in)            :: alpha, beta
    class(psb_s_vect_type), intent(inout) :: x, y, z
    integer(psb_ipk_), intent(out)       :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v) .and. allocated(z%v)) &
         & call z%v%mlt(alpha, x%v, y%v, beta, info, conjgx, conjgy)
  end subroutine s_vect_mlt_v_2

  module subroutine s_vect_mlt_av(alpha, x, y, beta, z, info)
    implicit none
    real(psb_spk_), intent(in)            :: alpha, beta
    real(psb_spk_), intent(in)            :: x(:)
    class(psb_s_vect_type), intent(inout) :: y, z
    integer(psb_ipk_), intent(out)        :: info
    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(z%v) .and. allocated(y%v)) call z%v%mlt(alpha, x, y%v, beta, info)
  end subroutine s_vect_mlt_av

  module subroutine s_vect_mlt_va(alpha, x, y, beta, z, info)
    implicit none
    real(psb_spk_), intent(in)            :: alpha, beta
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)            :: y(:)
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(z%v) .and. allocated(x%v)) call z%v%mlt(alpha, x%v, y, beta, info)
  end subroutine s_vect_mlt_va

  module subroutine s_vect_div_v(x, y, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) call x%v%div(y%v, info)
  end subroutine s_vect_div_v

  module subroutine s_vect_div_v2( x, y, z, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y, z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v) .and. allocated(z%v)) &
         & call z%v%div(x%v, y%v, info)
  end subroutine s_vect_div_v2

  module subroutine s_vect_div_v_check(x, y, info, flag)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)        :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) call x%v%div(y%v, info, flag)
  end subroutine s_vect_div_v_check

  module subroutine s_vect_div_v2_check(x, y, z, info, flag)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y, z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_)   :: i, n
    logical, intent(in) :: flag

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v) .and. allocated(z%v)) &
         & call z%v%div(x%v, y%v, info, flag)
  end subroutine s_vect_div_v2_check

  module subroutine s_vect_div_a2(x, y, z, info)
    implicit none
    real(psb_spk_), intent(in)            :: x(:), y(:)
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(z%v)) call z%v%div(x, y, info)
  end subroutine s_vect_div_a2

  module subroutine s_vect_div_a2_check(x, y, z, info, flag)
    implicit none
    real(psb_spk_), intent(in)           :: x(:), y(:)
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = psb_success_
    if(allocated(z%v)) call z%v%div(x, y, info, flag)
  end subroutine s_vect_div_a2_check

  module subroutine s_vect_inv_v(x, y, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) call y%v%inv(x%v, info)
  end subroutine s_vect_inv_v

  module subroutine s_vect_inv_v_check(x, y, info, flag)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) call y%v%inv(x%v, info, flag)
  end subroutine s_vect_inv_v_check

  module subroutine s_vect_inv_a2(x, y, info)
    implicit none
    real(psb_spk_), intent(inout)         :: x(:)
    class(psb_s_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n

    info = psb_success_
    if(allocated(y%v)) call y%v%inv(x, info)
  end subroutine s_vect_inv_a2

  module subroutine s_vect_inv_a2_check(x, y, info, flag)
    implicit none
    real(psb_spk_), intent(inout)         :: x(:)
    class(psb_s_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = psb_success_
    if(allocated(y%v)) call y%v%inv(x, info, flag)
  end subroutine s_vect_inv_a2_check

  module subroutine s_vect_acmp_a2(x, c, z, info)
    implicit none
    real(psb_spk_), intent(inout)         :: x(:)
    real(psb_spk_), intent(in)            :: c
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(z%v)) call z%acmp(x, c, info)
  end subroutine s_vect_acmp_a2

  module subroutine s_vect_acmp_v2(x, c, z, info)
    implicit none
    real(psb_spk_), intent(in)            :: c
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)         :: info

    info = psb_success_
    if(allocated(x%v) .and. allocated(z%v)) call z%v%acmp(x%v, c, info)
  end subroutine s_vect_acmp_v2

  module subroutine s_vect_scal(alpha, x)
    implicit none
    real(psb_spk_), intent(in)            :: alpha
    class(psb_s_vect_type), intent(inout) :: x

    if(allocated(x%v)) call x%v%scal(alpha)
  end subroutine s_vect_scal

  module subroutine s_vect_absval1(x)
    class(psb_s_vect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%absval()
  end subroutine s_vect_absval1

  module subroutine s_vect_absval2(x, y)
    class(psb_s_vect_type), intent(inout) :: x, y

    if(allocated(x%v)) then
      if(.not. allocated(y%v)) call y%bld(psb_size(x%v%v))
      call x%v%absval(y%v)
    end if
  end subroutine s_vect_absval2

  module function s_vect_nrm2(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_)  :: res

    res = szero
    if(allocated(x%v)) res = x%v%nrm2(n)
  end function s_vect_nrm2

  module function s_vect_nrm2_weight(n, x, w, aux) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: w
    class(psb_s_vect_type), intent(inout), optional :: aux
    real(psb_spk_)  :: res

    integer(psb_ipk_) :: info
    ! Temp vectors
    type(psb_s_vect_type) :: wtemp

    info = psb_success_
    if(allocated(w%v)) then
      if(.not. present(aux)) then
        allocate(wtemp%v, mold = w%v)
        call wtemp%v%bld(w%get_vect())
      else
        call psb_geaxpby(n, sone, w%v%v, szero, aux%v%v, info)
      end if
    else
      info = -1
    end if
    if(info /= psb_success_) then
      res = -sone
      return
    end if

    if(allocated(x%v)) then
      if(.not. present(aux)) then
        call wtemp%v%mlt(x%v, info)
        res = wtemp%v%nrm2(n)
      else
        call aux%v%mlt(x%v, info)
        res = aux%v%nrm2(n)
      end if
    else
      res = szero
    end if

    if(.not. present(aux)) call wtemp%free(info)
  end function s_vect_nrm2_weight
 
  module function s_vect_nrm2_weight_mask(n, x, w, id, info, aux) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: w, id
    integer(psb_ipk_), intent(out)        :: info
    class(psb_s_vect_type), intent(inout), optional :: aux
    real(psb_spk_)  :: res

    ! Temp vectors
    type(psb_s_vect_type) :: wtemp

    info = psb_success_ 
    if( allocated(w%v) ) then
      if(.not. present(aux)) then
        allocate(wtemp%v, mold = w%v)
        call wtemp%v%bld(w%get_vect())
      else
        call psb_geaxpby(n, sone, w%v%v, szero, aux%v%v, info)
      end if
    else
      info = -1
    end if
    if(info /= psb_success_) then
      res = -sone
      return
    end if

    if(allocated(x%v) .and. allocated(id%v)) then
      if(.not. present(aux)) then
        where(abs(id%v%v) <= szero) wtemp%v%v = szero
        call wtemp%set_host()
        call wtemp%v%mlt(x%v, info)
        res = wtemp%v%nrm2(n)
      else
        where(abs(id%v%v) <= szero) aux%v%v = szero
        call aux%set_host()
        call aux%v%mlt(x%v, info)
        res = aux%v%nrm2(n)
      end if
    else
      res = szero
    end if

    if(.not. present(aux)) call wtemp%free(info)
  end function s_vect_nrm2_weight_mask

  module function s_vect_amax(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_)  :: res

    res = szero
    if(allocated(x%v)) res = x%v%amax(n)
  end function s_vect_amax

  module function s_vect_min(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_)  :: res

    res = HUGE(szero)
    if(allocated(x%v)) res = x%v%minreal(n)
  end function s_vect_min

  module function s_vect_asum(n, x) result(res)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)           :: n
    real(psb_spk_)  :: res
    
    res = szero
    if(allocated(x%v)) res = x%v%asum(n)
  end function s_vect_asum

  module subroutine s_vect_mask_a(c, x, m, t, info)
    implicit none
    real(psb_spk_), intent(inout)        :: c(:)
    real(psb_spk_), intent(inout)        :: x(:)
    class(psb_s_vect_type), intent(inout) :: m
    logical, intent(out)                  :: t
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(m%v)) call m%mask(c, x, t, info)
  end subroutine s_vect_mask_a

  module subroutine s_vect_mask_v(c, x, m, t, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: c
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: m
    logical, intent(out)                  :: t
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(x%v) .and. allocated(c%v)) call m%v%mask(x%v, c%v, t, info)
  end subroutine s_vect_mask_v

  module function s_vect_minquotient_v(x, y, info) result(z)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    class(psb_s_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info
    real(psb_spk_)  :: z

    info = psb_success_
    if(allocated(x%v) .and. allocated(y%v)) z = x%v%minquotient(y%v, info)
  end function s_vect_minquotient_v

  module function s_vect_minquotient_a2(x, y, info) result(z)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(inout)         :: y(:)
    integer(psb_ipk_), intent(out)       :: info
    real(psb_spk_)  :: z

    info = psb_success_
    z = x%v%minquotient(y, info)
  end function s_vect_minquotient_a2

  module subroutine s_vect_addconst_a2(x, b, z, info)
    implicit none
    real(psb_spk_), intent(inout)         :: x(:)
    real(psb_spk_), intent(in)           :: b
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(z%v)) call z%addconst(x, b, info)
  end subroutine s_vect_addconst_a2

  module subroutine s_vect_addconst_v2(x, b, z, info)
    implicit none
    class(psb_s_vect_type), intent(inout) :: x
    real(psb_spk_), intent(in)           :: b
    class(psb_s_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(allocated(x%v) .and. allocated(z%v)) call z%v%addconst(x%v, b, info)
  end subroutine s_vect_addconst_v2
end submodule psb_s_vect_impl


submodule (psb_s_multivect_mod) psb_s_multivect_impl
  use psi_serial_mod
  use psb_realloc_mod
  use psb_s_vect_mod
contains
  module procedure s_mvect_trsm
    integer(psb_ipk_) :: n

    info = psb_err_invalid_mvect_state_
    if (.not. allocated(x%v)) return
    n = x%get_ncols()
    info = psb_err_invalid_mvect_size_
    if (nr < 0 .or. nr > x%get_nrows() .or. x%get_nrows() > huge(0_psb_mpk_) .or. &
        n > huge(0_psb_mpk_) .or. size(t,1,kind=psb_ipk_) /= n .or. size(t,2,kind=psb_ipk_) /= n) return
    info = psb_success_
    if (nr > 0 .and. n > 0) call x%v%trsm(nr, t, info)
  end procedure

  module procedure s_mvect_qr_factor_local
    use psb_error_mod, only : psb_get_errstatus
    if (.not. x%v%is_host()) then
      call x%sync()
      info = psb_err_internal_error_
      if (psb_get_errstatus() /= 0) return
    end if
    call x%v%qr_factor_local(rows, factor, tau, r, info)
  end procedure

  module subroutine psb_s_swap_multivect(x, y, info)
    implicit none
    class(psb_s_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)             :: info

    type(psb_s_multivect_type) :: tmp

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
  end subroutine psb_s_swap_multivect

  module function s_mvect_is_remote_build(x) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: x
    logical :: res
    
    res = (x%remote_build == psb_matbld_remote_)
  end function s_mvect_is_remote_build

  module subroutine s_mvect_set_remote_build(x, val)
    implicit none
    class(psb_s_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if(present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine s_mvect_set_remote_build

  module function s_mvect_get_nrmv(x) result(res)
    class(psb_s_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%nrmv
  end function s_mvect_get_nrmv

  module subroutine s_mvect_set_nrmv(x, val)
    class(psb_s_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: val

    x%nrmv = val
  end subroutine s_mvect_set_nrmv

  module subroutine psb_s_set_multivect_default(v)
    implicit none
    class(psb_s_base_multivect_type), intent(in) :: v

    if(allocated(psb_s_base_multivect_default)) then
      deallocate(psb_s_base_multivect_default)
    end if
    allocate(psb_s_base_multivect_default, mold = v)
  end subroutine psb_s_set_multivect_default

  module function psb_s_get_multivect_default(v) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: v
    class(psb_s_base_multivect_type), pointer :: res

    res => psb_s_get_base_multivect_default()
  end function psb_s_get_multivect_default

  module function psb_s_get_base_multivect_default() result(res)
    implicit none
    class(psb_s_base_multivect_type), pointer :: res

    if(.not. allocated(psb_s_base_multivect_default)) then
      allocate(psb_s_base_multivect_type :: psb_s_base_multivect_default)
    end if

    res => psb_s_base_multivect_default
  end function psb_s_get_base_multivect_default

  module subroutine s_mvect_clone(x, y, info)
    implicit none
    class(psb_s_multivect_type), intent(inout)  :: x, y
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
  end subroutine s_mvect_clone

  module subroutine s_mvect_bld_x(x, invect, mold)
    class(psb_s_multivect_type), intent(out)  :: x
    real(psb_spk_), intent(in)                :: invect(:, :)
    class(psb_s_base_multivect_type), intent(in), optional :: mold

    integer(psb_ipk_) :: info
    info = psb_success_

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_s_get_base_multivect_default())
    endif

    if(info == psb_success_) call x%v%bld(invect)
  end subroutine s_mvect_bld_x

  module subroutine s_mvect_bld_n(x, m, n, mold, scratch)
    class(psb_s_multivect_type), intent(out)  :: x
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_s_base_multivect_type), intent(in), optional  :: mold
    logical, intent(in), optional                           :: scratch

    integer(psb_ipk_) :: info
    info = psb_success_

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(x%v, stat = info, mold = psb_s_get_base_multivect_default())
    endif

    if(info == psb_success_) call x%v%bld(m, n, scratch = scratch)
  end subroutine s_mvect_bld_n

  module function s_mvect_get_vect(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    real(psb_spk_), allocatable                 :: res(:, :)
    integer(psb_ipk_) :: info

    if(allocated(x%v)) then
      res = x%v%get_vect()
    end if
  end function s_mvect_get_vect

  module subroutine s_mvect_set_scal(x, val, rfirst, rlast)
    class(psb_s_multivect_type), intent(inout)  :: x
    real(psb_spk_), intent(in)                  :: val
    integer(psb_ipk_), optional :: rfirst, rlast

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val, rfirst, rlast)
  end subroutine s_mvect_set_scal

  module subroutine s_mvect_set_vect(x, val)
    class(psb_s_multivect_type), intent(inout)  :: x
    real(psb_spk_), intent(in)                  :: val(:, :)

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(val)
  end subroutine s_mvect_set_vect

  module subroutine s_mvect_set_colm(x, cidx, val, rfirst, rlast)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: cidx
    real(psb_spk_), intent(in)                  :: val
    integer(psb_ipk_), optional :: rfirst, rlast

    integer(psb_ipk_) :: info
    if(allocated(x%v)) call x%v%set(cidx, val, rfirst, rlast)
  end subroutine s_mvect_set_colm

  module function s_mvect_get_nrows(x) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_nrows()
  end function s_mvect_get_nrows

  module function s_mvect_get_ncols(x) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%get_ncols()
  end function s_mvect_get_ncols

  module function s_mvect_sizeof(x) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: x
    integer(psb_epk_) :: res

    res = 0
    if(allocated(x%v)) res = x%v%sizeof()
  end function s_mvect_sizeof

  module function s_mvect_get_fmt(x) result(res)
    implicit none
    class(psb_s_multivect_type), intent(in) :: x
    character(len=5) :: res

    res = 'NULL'
    if(allocated(x%v)) res = x%v%get_fmt()
  end function s_mvect_get_fmt

  module subroutine s_mvect_all(m, n, x, info, mold)
    implicit none
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_s_multivect_type), intent(out)  :: x
    integer(psb_ipk_), intent(out)            :: info
    class(psb_s_base_multivect_type), intent(in), optional :: mold

    if(present(mold)) then
      allocate(x%v, stat = info, mold = mold)
    else
      allocate(psb_s_base_multivect_type :: x%v, stat = info)
    endif
    if(info == psb_success_) then
      call x%v%all(m, n, info)
    else
      info = psb_err_alloc_dealloc_
    end if
    call x%set_bld()
  end subroutine s_mvect_all

  module subroutine s_mvect_reall(m, n, x, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(.not. allocated(x%v)) call x%all(m, n, info)
    if(info == psb_success_) call x%asb(m, n, info)
  end subroutine s_mvect_reall

  module subroutine s_mvect_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%zero()
  end subroutine s_mvect_zero

  module subroutine s_mvect_asb(m, n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    if(allocated(x%v)) then
      call x%v%asb(m, n, info)
      if(info == psb_success_) call x%set_asb()
    end if
  end subroutine s_mvect_asb

  module subroutine s_mvect_sync(x)
    implicit none
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%sync()
  end subroutine s_mvect_sync

  module subroutine s_mvect_gthab(n, idx, alpha, x, beta, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    real(psb_spk_)              :: alpha, beta, y(:)
    class(psb_s_multivect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, alpha, beta, y)
  end subroutine s_mvect_gthab

  module subroutine s_mvect_gthzv(n, idx, x, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    real(psb_spk_)              :: y(:)
    class(psb_s_multivect_type) :: x

    if(allocated(x%v)) call x%v%gth(n, idx, y)
  end subroutine s_mvect_gthzv

  module subroutine s_mvect_gthzv_x(i, n, idx, x, y)
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_s_multivect_type) :: x
    real(psb_spk_)              :: y(:)

    if(allocated(x%v)) call x%v%gth(i, n, idx, y)
  end subroutine s_mvect_gthzv_x

  module subroutine s_mvect_sctb(n, idx, x, beta, y)
    use psi_serial_mod
    integer(psb_mpk_)           :: n
    integer(psb_ipk_)           :: idx(:)
    real(psb_spk_)              :: beta, x(:)
    class(psb_s_multivect_type) :: y

    if(allocated(y%v)) call y%v%sct(n, idx, x, beta)
  end subroutine s_mvect_sctb

  module subroutine s_mvect_sctb_x(i, n, idx, x, beta, y)
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    real(psb_spk_)              :: beta, x(:)
    class(psb_s_multivect_type) :: y

    if(allocated(y%v)) call y%v%sct(i, n, idx, x, beta)
  end subroutine s_mvect_sctb_x

  module subroutine s_mvect_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_s_multivect_type), intent(inout)  :: x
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
  end subroutine s_mvect_free
  
  module subroutine s_mvect_reinit(x, info)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(allocated(x%v)) call x%v%reinit(info)
    if(info == psb_success_) then
      call x%set_nrmv(izero)
      call x%set_upd()
    end if
  end subroutine s_mvect_reinit

  module subroutine s_mvect_set_ncfs(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_ncfs(n)
  end subroutine s_mvect_set_ncfs

  module function s_mvect_get_ncfs(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) res = x%v%get_ncfs()
  end function s_mvect_get_ncfs

  module subroutine s_mvect_set_dupl(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_dupl(n)
  end subroutine s_mvect_set_dupl

  module function s_mvect_get_dupl(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    res = psb_dupl_null_
    if(allocated(x%v)) res = x%v%get_dupl()
  end function s_mvect_get_dupl

  module subroutine s_mvect_set_state(n, x)
    integer(psb_ipk_)                           :: n
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_state(n)
  end subroutine s_mvect_set_state

  module function s_mvect_get_state(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_) :: res

    if(allocated(x%v)) res = x%v%get_state()
  end function s_mvect_get_state

  module subroutine s_mvect_set_null(x)
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_null()
  end subroutine s_mvect_set_null

  module function s_mvect_is_null(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_null()
  end function s_mvect_is_null

  module subroutine s_mvect_set_bld(x)
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_bld()
  end subroutine s_mvect_set_bld

  module function s_mvect_is_bld(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_bld()
  end function s_mvect_is_bld

  module subroutine s_mvect_set_upd(x)
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_upd()
  end subroutine s_mvect_set_upd

  module function s_mvect_is_upd(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_upd()
  end function s_mvect_is_upd

  module subroutine s_mvect_set_asb(x)
    class(psb_s_multivect_type), intent(inout)  :: x

    if(allocated(x%v)) call x%v%set_asb()
  end subroutine s_mvect_set_asb

  module function s_mvect_is_asb(x) result(res)
    class(psb_s_multivect_type), intent(inout)  :: x
    logical :: res

    res = .false.
    if(allocated(x%v)) res = x%v%is_asb()
  end function s_mvect_is_asb

  module subroutine s_mvect_ins(n, irl, val, x, maxr, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: n, maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    real(psb_spk_), intent(in)                  :: val(:, :)
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, dupl

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if
    dupl = x%get_dupl()
    call x%v%ins(n, irl, val, dupl, maxr, info)
  end subroutine s_mvect_ins

  module subroutine s_mvect_cnv(x, mold)
    use psb_error_mod, only : psb_errpush, psb_errstatus_fatal
    class(psb_s_multivect_type), intent(inout)  :: x
    class(psb_s_base_multivect_type), intent(in), optional :: mold

    class(psb_s_base_multivect_type), allocatable :: tmp
    integer(psb_ipk_) :: info

    if(present(mold)) then
      allocate(tmp, stat = info, mold = mold)
    else
      allocate(tmp, stat = info, mold = psb_s_get_base_multivect_default())
    endif
    if(info /= psb_success_) then
      call psb_errpush(psb_err_alloc_dealloc_, 's_mvect_cnv')
      return
    end if

    if(allocated(x%v)) then
      call x%v%sync()
      call x%v%base_cpy(tmp)
      if(psb_errstatus_fatal()) return
      call x%v%free(info)
    end if

    call move_alloc(tmp, x%v)
  end subroutine s_mvect_cnv

  module subroutine s_mvect_extract_col(m, alpha, x, idx_x, beta, y, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_x
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x
    class(psb_s_vect_type), intent(inout)       :: y
    integer(psb_ipk_), intent(out)              :: info

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_vect_state_
      return
    endif

    if(idx_x <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_x > x%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call x%v%axpby(m, alpha, idx_x, beta, y%v, info)
  end subroutine s_mvect_extract_col

  module subroutine s_mvect_axpby_v_idxs(m, alpha, x, beta, y, idx_y, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_y
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    endif

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(idx_y <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_y > y%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call y%v%axpby(m, alpha, x%v, beta, idx_y, info)
  end subroutine s_mvect_axpby_v_idxs
  
  module subroutine s_mvect_axpby_v_full(m, alpha, x, beta, y, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_ 
      return
    endif

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_mvect_state_ 
      return
    endif
    
    call y%v%axpby(m, alpha, x%v, beta, info)
  end subroutine s_mvect_axpby_v_full
  
  module subroutine s_mvect_axpby_m_idxs(m, alpha, x, idx_x, beta, y, idx_y, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_x, idx_y
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_  
      return
    endif

    if(idx_y <= 0 .or. idx_x <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_y > y%get_ncols() .or. idx_x > x%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call y%v%axpby(m, alpha, x%v, idx_x, beta, idx_y, info)
  end subroutine s_mvect_axpby_m_idxs
  
  module subroutine s_mvect_axpby_m_full(m, alpha, x, beta, y, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    ! Multivector with different size rise error
    if(x%get_ncols() /= y%get_ncols()) then
      info = psb_err_invalid_mvect_size_
      return
    endif
    
    call y%v%axpby(m, alpha, x%v, beta, info)
  end subroutine s_mvect_axpby_m_full

  module subroutine s_mvect_axpby_m_full_out(m, alpha, x, beta, y, z, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y, z
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    ! Multivector with different size rise error
    if((z%get_ncols() /= x%get_ncols()) .or. (z%get_ncols() /= y%get_ncols())) then
      info = psb_err_invalid_mvect_size_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, beta, y%v, info)
  end subroutine s_mvect_axpby_m_full_out
  
  module subroutine s_mvect_axpbycz_vv(m, alpha, x, beta, y, gamma, z, idx_z, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_z
    real(psb_spk_), intent(in)                  :: alpha, beta, gamma
    class(psb_s_vect_type), intent(inout)       :: x, y
    class(psb_s_multivect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_vect_state_
      return
    endif

    if(.not. allocated(z%v)) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(idx_z <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_z > z%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, beta, y%v, gamma, idx_z, info)
  end subroutine s_mvect_axpbycz_vv

  module subroutine s_mvect_axpbycz_mv(m, alpha, x, beta, y, idx_y, gamma, z, idx_z, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_y, idx_z
    real(psb_spk_), intent(in)                  :: alpha, beta, gamma
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y, z
    integer(psb_ipk_), intent(out)              :: info

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    endif

    if((.not. allocated(y%v)) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(idx_y <= 0 .or. idx_z <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_y > y%get_ncols() .or. idx_z > z%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, beta, y%v, idx_y, gamma, idx_z, info)
  end subroutine s_mvect_axpbycz_mv

  module subroutine s_mvect_axpbycz_mm_idxs(m, alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_x, idx_y, idx_z
    real(psb_spk_), intent(in)                  :: alpha, beta, gamma
    class(psb_s_multivect_type), intent(inout)  :: x, y, z
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(idx_x <= 0 .or. idx_y <= 0 .or. idx_z <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_x > x%get_ncols() .or. idx_y > y%get_ncols() .or. idx_z > z%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, idx_x, beta, y%v, idx_y, gamma, idx_z, info)
  end subroutine s_mvect_axpbycz_mm_idxs

  module subroutine s_mvect_axpbycz_mm_full(m, alpha, x, beta, y, gamma, z, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x, y, z
    real(psb_spk_), intent(in)                  :: alpha, beta, gamma
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if((x%get_ncols() /= y%get_ncols()) .or. (x%get_ncols() /= z%get_ncols())) then
      info = psb_err_invalid_mvect_size_
      return
    endif
    
    call z%v%axpby(m, alpha, x%v, beta, y%v, gamma, info)
  end subroutine s_mvect_axpbycz_mm_full
  
  module subroutine s_mvect_axpbycz_mm_out(m, alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, w, idx_w, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_x, idx_y, idx_z, idx_w
    real(psb_spk_), intent(in)                  :: alpha, beta, gamma
    class(psb_s_multivect_type), intent(inout)  :: x, y, z, w
    integer(psb_ipk_), intent(out)              :: info

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) & 
        .or. (.not. allocated(z%v)).or. (.not. allocated(w%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if((idx_x <= 0) .or. (idx_y <= 0) .or. (idx_z <= 0) .or. (idx_w <= 0)) then
      info = psb_err_iarg_neg_
      return
    endif

    if((idx_x > x%get_ncols()) .or. (idx_y > y%get_ncols()) & 
          .or. (idx_z > z%get_ncols()) .or. (idx_w > w%get_ncols())) then
      info = psb_err_entry_out_of_bounds_
      return
    endif
    
    call w%v%axpby(m, alpha, x%v, idx_x, beta, y%v, idx_y, gamma, z%v, idx_z, idx_w, info)
  end subroutine s_mvect_axpbycz_mm_out
  
  module subroutine s_mvect_colspan1D(m, x, coeff, y, info, upd_flag)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x
    real(psb_spk_), intent(in)                  :: coeff(:)
    class(psb_s_vect_type), intent(inout)       :: y 
    integer(psb_ipk_), intent(out)              :: info
    logical, intent(in)                         :: upd_flag

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_vect_state_
      return
    endif

    call x%v%axpby(m, coeff, y%v, info, upd_flag)
  end subroutine s_mvect_colspan1D

  module subroutine s_mvect_colspan2D(m, x, coeff, y, info, upd_flag)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x, y
    real(psb_spk_), intent(in)                  :: coeff(:, :)
    integer(psb_ipk_), intent(out)              :: info
    logical, intent(in)                         :: upd_flag

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    call x%v%axpby(m, coeff, y%v, info, upd_flag)
  end subroutine s_mvect_colspan2D

  module subroutine s_mvect_dot_mm(m, x, y, res, info)
    implicit none
    integer(psb_ipk_), intent(in)              :: m
    class(psb_s_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(out)             :: info
    real(psb_spk_), intent(out)                :: res(:, :)

    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    endif

    call x%v%dotsbr(m, y%v, res, info)
  end subroutine s_mvect_dot_mm

  module subroutine s_mvect_dot_mv(m, x, y, res, info)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x
    class(psb_s_vect_type), intent(inout)       :: y
    integer(psb_ipk_), intent(out)              :: info
    real(psb_spk_), intent(out)                 :: res(:)

    if(.not. allocated(x%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    call x%v%dotsbr(m, y%v, res, info)
  end subroutine s_mvect_dot_mv

  module subroutine s_mvect_mlt_v_full(m, alpha, x, y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    call y%v%mlt(m, alpha, x%v, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_v_full

  module subroutine s_mvect_mlt_v_idxs(m, alpha, x, y, idx_y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(in)               :: idx_y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if
    
    if(idx_y <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_y > y%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call y%v%mlt(m, alpha, x%v, idx_y, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_v_idxs

  module subroutine s_mvect_mlt_m_full(m, alpha, x, y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    ! Multivector with different size rise error
    if(x%get_ncols() /= y%get_ncols()) then
      info = psb_err_invalid_mvect_size_
      return
    endif

    call y%v%mlt(m, alpha, x%v, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_m_full

  module subroutine s_mvect_mlt_m_idxs(m, alpha, x, idx_x, y, idx_y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(in)               :: idx_x, idx_y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if((idx_y <= 0) .or. (idx_x <= 0)) then
      info = psb_err_iarg_neg_
      return
    endif

    if((idx_y > y%get_ncols()) .or. (idx_x > x%get_ncols())) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call y%v%mlt(m, alpha, x%v, idx_x, idx_y, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_m_idxs

  module subroutine s_mvect_mlt_vv_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x, y
    class(psb_s_multivect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(z%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    call z%v%mlt(m, alpha, x%v, y%v, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_vv_full_out

  module subroutine s_mvect_mlt_vv_idxs_out(m, alpha, x, y, beta, z, idx_z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x, y
    class(psb_s_multivect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(in)               :: idx_z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(z%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if(idx_z <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_z > z%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call z%v%mlt(m, alpha, x%v, y%v, beta, idx_z, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_vv_idxs_out

  module subroutine s_mvect_mlt_vm_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y, z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(y%v) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    call z%v%mlt(m, alpha, x%v, y%v, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_vm_full_out

  module subroutine s_mvect_mlt_vm_idxs_out(m, alpha, x, y, idx_y, beta, z, idx_z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x
    class(psb_s_multivect_type), intent(inout)  :: y, z
    integer(psb_ipk_), intent(in)               :: idx_y, idx_z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if(.not. allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if((.not. allocated(y%v)).or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if
    
    if((idx_y <= 0) .or. (idx_z <= 0)) then
      info = psb_err_iarg_neg_
      return
    endif

    if((idx_y > y%get_ncols()) .or. (idx_z > z%get_ncols())) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call z%v%mlt(m, alpha, x%v, y%v, idx_y, beta, idx_z, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_vm_idxs_out

  module subroutine s_mvect_mlt_mm_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y, z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) &
          .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    ! Multivector with different size rise error
    if((z%get_ncols() /= x%get_ncols()) .or. (z%get_ncols() /= y%get_ncols())) then
      info = psb_err_invalid_mvect_size_
      return
    endif
    
    call z%v%mlt(m, alpha, x%v, y%v, beta, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_mm_full_out

  module subroutine s_mvect_mlt_mm_idxs_out(m, alpha, x, idx_x, y, idx_y, beta, z, idx_z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y, z
    integer(psb_ipk_), intent(in)               :: idx_x, idx_y, idx_z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(y%v)) &
          .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if((idx_z <= 0) .or. (idx_y <= 0) .or. (idx_x <= 0)) then
      info = psb_err_iarg_neg_
      return
    endif

    if((idx_z > z%get_ncols()) .or. (idx_y > y%get_ncols()) &
          .or. (idx_x > x%get_ncols())) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call z%v%mlt(m, alpha, x%v, idx_x, y%v, idx_y, beta, idx_z, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_mm_idxs_out
  
  module subroutine s_mvect_mlt_vm_ext(m, alpha, x, y, idx_y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_vect_type), intent(inout)       :: x, z
    class(psb_s_multivect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(in)               :: idx_y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(z%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if(.not. allocated(y%v)) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if(idx_y <= 0) then
      info = psb_err_iarg_neg_
      return
    endif

    if(idx_y > y%get_ncols()) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call y%v%mlt(m, alpha, x%v, idx_y, beta, z%v, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_vm_ext
  
  module subroutine s_mvect_mlt_mm_ext(m, alpha, x, idx_x, y, idx_y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    real(psb_spk_), intent(in)                  :: alpha, beta
    class(psb_s_multivect_type), intent(inout)  :: x, y
    integer(psb_ipk_), intent(in)               :: idx_x, idx_y
    class(psb_s_vect_type), intent(inout)       :: z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy   !TO DO: remove from real cases?

    info = psb_success_
    if((.not. allocated(x%v)) .or. (.not. allocated(y%v))) then
      info = psb_err_invalid_mvect_state_
      return
    end if

    if(.not. allocated(z%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if

    if((idx_y <= 0) .or. (idx_x <= 0)) then
      info = psb_err_iarg_neg_
      return
    endif

    if((idx_y > y%get_ncols()) .or. (idx_x > x%get_ncols())) then
      info = psb_err_entry_out_of_bounds_
      return
    endif

    call y%v%mlt(m, alpha, x%v, idx_x, idx_y, beta, z%v, info, conjgx, conjgy)
  end subroutine s_mvect_mlt_mm_ext

  module function s_mvect_nrm2_full(m, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x
    real(psb_spk_), allocatable :: res(:)

    if(.not. allocated(x%v)) then
      res = szero
      return
    end if
    
    res = x%v%nrm2(m)
  end function s_mvect_nrm2_full
  
  module function s_mvect_nrm2_idxs(m, x, idx) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_s_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: idx
    real(psb_spk_)  :: res

    if(.not. allocated(x%v)) then
      res = szero
      return
    end if
    
    res = x%v%nrm2(m, idx)
  end function s_mvect_nrm2_idxs

  !!$  module subroutine s_mvect_scal(alpha, x)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    real(psb_spk_), intent(in)                 :: alpha
  !!$    class(psb_s_multivect_type), intent(inout) :: x
  !!$
  !!$    if(allocated(x%v)) call x%v%scal(alpha)
  !!$  end subroutine s_mvect_scal
  !!$
  !!$  module function s_mvect_amax(n, x) result(res)
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)              :: n
  !!$    class(psb_s_multivect_type), intent(inout) :: x
  !!$    real(psb_spk_) :: res
  !!$
  !!$    if(allocated(x%v)) then
  !!$      res = x%v%amax(n)
  !!$    else
  !!$      res = szero
  !!$    end if
  !!$  end function s_mvect_amax
  !!$
  !!$  module function s_mvect_asum(n, x) result(res)
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)              :: n
  !!$    class(psb_s_multivect_type), intent(inout) :: x
  !!$    real(psb_spk_) :: res
  !!$
  !!$    if(allocated(x%v)) then
  !!$      res = x%v%asum(n)
  !!$    else
  !!$      res = szero
  !!$    end if
  !!$  end function s_mvect_asum
end submodule psb_s_multivect_impl
