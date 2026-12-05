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
! package: psb_z_vect_mod
!
! This module contains the definition of the psb_z_vect type which
! is the outer container for dense vectors.
! Therefore all methods simply invoke the corresponding methods of the
! inner component.
!
module psb_z_vect_mod

  use psb_realloc_mod
  use psb_z_base_vect_mod
  use psb_i_vect_mod

  type psb_z_vect_type
    class(psb_z_base_vect_type), allocatable :: v
    integer(psb_ipk_) :: nrmv = 0
    integer(psb_ipk_) :: remote_build=psb_matbld_noremote_
    integer(psb_ipk_) :: dupl = psb_dupl_add_
    complex(psb_dpk_), allocatable :: rmtv(:)
    integer(psb_lpk_), allocatable :: rmidx(:)
  contains
    procedure, pass(x) :: get_nrows => z_vect_get_nrows
    procedure, pass(x) :: sizeof   => z_vect_sizeof
    procedure, pass(x) :: get_fmt  => z_vect_get_fmt
    procedure, pass(x) :: is_remote_build => z_vect_is_remote_build
    procedure, pass(x) :: set_remote_build => z_vect_set_remote_build
    procedure, pass(x) :: get_nrmv => z_vect_get_nrmv
    procedure, pass(x) :: set_nrmv => z_vect_set_nrmv
    procedure, pass(x) :: all      => z_vect_all
    procedure, pass(x) :: reall    => z_vect_reall
    procedure, pass(x) :: zero     => z_vect_zero
    procedure, pass(x) :: asb      => z_vect_asb
    procedure, pass(x) :: set_dupl => z_vect_set_dupl 
    procedure, pass(x) :: get_dupl => z_vect_get_dupl
    procedure, pass(x) :: set_ncfs => z_vect_set_ncfs 
    procedure, pass(x) :: get_ncfs => z_vect_get_ncfs
    procedure, pass(x) :: set_state => z_vect_set_state
    procedure, pass(x) :: set_null  => z_vect_set_null
    procedure, pass(x) :: set_bld   => z_vect_set_bld
    procedure, pass(x) :: set_upd   => z_vect_set_upd
    procedure, pass(x) :: set_asb   => z_vect_set_asb
    procedure, pass(x) :: get_state => z_vect_get_state
    procedure, pass(x) :: is_null   => z_vect_is_null
    procedure, pass(x) :: is_bld    => z_vect_is_bld
    procedure, pass(x) :: is_upd    => z_vect_is_upd
    procedure, pass(x) :: is_asb    => z_vect_is_asb
    procedure, pass(x) :: reinit    => z_vect_reinit

    procedure, pass(x) :: gthab    => z_vect_gthab
    procedure, pass(x) :: gthzv    => z_vect_gthzv
    generic, public    :: gth      => gthab, gthzv
    procedure, pass(y) :: sctb     => z_vect_sctb
    generic, public    :: sct      => sctb
    procedure, pass(x) :: free     => z_vect_free
    procedure, pass(x) :: ins_a    => z_vect_ins_a
    procedure, pass(x) :: ins_v    => z_vect_ins_v
    generic, public    :: ins      => ins_v, ins_a
    procedure, pass(x) :: bld_x    => z_vect_bld_x
    procedure, pass(x) :: bld_mn   => z_vect_bld_mn
    procedure, pass(x) :: bld_en   => z_vect_bld_en
    generic, public    :: bld      => bld_x, bld_mn, bld_en
    procedure, pass(x) :: get_vect => z_vect_get_vect
    procedure, pass(x) :: cnv      => z_vect_cnv
    procedure, pass(x) :: set_scal => z_vect_set_scal
    procedure, pass(x) :: set_vect => z_vect_set_vect
    generic, public    :: set      => set_vect, set_scal
    procedure, pass(x) :: clone    => z_vect_clone

    procedure, pass(x) :: sync     => z_vect_sync
    procedure, pass(x) :: is_host  => z_vect_is_host
    procedure, pass(x) :: is_dev   => z_vect_is_dev
    procedure, pass(x) :: is_sync  => z_vect_is_sync
    procedure, pass(x) :: set_host => z_vect_set_host
    procedure, pass(x) :: set_dev  => z_vect_set_dev
    procedure, pass(x) :: set_sync => z_vect_set_sync
    procedure, pass(x) :: check_addr => z_vect_check_addr

    procedure, pass(x) :: get_entry => z_vect_get_entry
    procedure, pass(x) :: set_entry => z_vect_set_entry

    procedure, pass(x) :: dot_v    => z_vect_dot_v
    procedure, pass(x) :: dot_a    => z_vect_dot_a
    generic, public    :: dot      => dot_v, dot_a
    procedure, pass(x) :: dot3v    => z_vect_dot3v
    procedure, pass(y) :: axpby_v  => z_vect_axpby_v
    procedure, pass(y) :: axpby_a  => z_vect_axpby_a
    procedure, pass(z) :: axpby_v2  => z_vect_axpby_v2
    procedure, pass(z) :: axpby_a2  => z_vect_axpby_a2
    generic, public    :: axpby    => axpby_v, axpby_a, axpby_v2, axpby_a2
    procedure, pass(z) :: upd_xyz  => z_vect_upd_xyz
    procedure, pass(z) :: xyzw     => z_vect_xyzw
    procedure, pass(y) :: mlt_v    => z_vect_mlt_v
    procedure, pass(y) :: mlt_a    => z_vect_mlt_a
    procedure, pass(z) :: mlt_a_2  => z_vect_mlt_a_2
    procedure, pass(z) :: mlt_v_2  => z_vect_mlt_v_2
    procedure, pass(z) :: mlt_va   => z_vect_mlt_va
    procedure, pass(z) :: mlt_av   => z_vect_mlt_av
    generic, public    :: mlt      => mlt_v, mlt_a, mlt_a_2,&
         & mlt_v_2, mlt_av, mlt_va
    procedure, pass(x) :: div_v    => z_vect_div_v
    procedure, pass(z) :: div_v2    => z_vect_div_v2
    procedure, pass(x) :: div_v_check => z_vect_div_v_check
    procedure, pass(x) :: div_v2_check => z_vect_div_v2_check
    procedure, pass(z) :: div_a2   => z_vect_div_a2
    procedure, pass(z) :: div_a2_check => z_vect_div_a2_check
    generic, public    :: div      => div_v, div_v2, div_v_check, &
                                        div_v2_check, div_a2, div_a2_check
    procedure, pass(y) :: inv_v    => z_vect_inv_v
    procedure, pass(y) :: inv_v_check => z_vect_inv_v_check
    procedure, pass(y) :: inv_a2   => z_vect_inv_a2
    procedure, pass(y) :: inv_a2_check => z_vect_inv_a2_check
    generic, public    :: inv      => inv_v, inv_v_check, inv_a2, inv_a2_check
    procedure, pass(x) :: scal     => z_vect_scal
    procedure, pass(x) :: absval1  => z_vect_absval1
    procedure, pass(x) :: absval2  => z_vect_absval2
    generic, public    :: absval   => absval1, absval2
    procedure, pass(x) :: nrm2std  => z_vect_nrm2
    procedure, pass(x) :: nrm2weight => z_vect_nrm2_weight
    procedure, pass(x) :: nrm2weightmask => z_vect_nrm2_weight_mask
    generic, public    :: nrm2     => nrm2std, nrm2weight, nrm2weightmask
    procedure, pass(x) :: amax     => z_vect_amax
    procedure, pass(x) :: asum     => z_vect_asum
    procedure, pass(z) :: acmp_a2   => z_vect_acmp_a2
    procedure, pass(z) :: acmp_v2   => z_vect_acmp_v2
    generic, public    :: acmp      => acmp_a2, acmp_v2
    procedure, pass(z) :: addconst_a2   => z_vect_addconst_a2
    procedure, pass(z) :: addconst_v2   => z_vect_addconst_v2
    generic, public    :: addconst      => addconst_a2, addconst_v2


  end type psb_z_vect_type

  public  :: psb_z_vect
  private :: constructor, size_const
  interface psb_z_vect
    module procedure constructor, size_const
  end interface psb_z_vect

  private :: z_vect_get_nrows, z_vect_sizeof, z_vect_get_fmt, &
       & z_vect_all, z_vect_reall, z_vect_zero,  z_vect_asb, &
       & z_vect_gthab, z_vect_gthzv, z_vect_sctb, &
       & z_vect_free, z_vect_ins_a, z_vect_ins_v, z_vect_bld_x, &
       & z_vect_bld_mn, z_vect_bld_en, z_vect_get_vect, &
       & z_vect_cnv, z_vect_set_scal, &
       & z_vect_set_vect, z_vect_clone, z_vect_sync, z_vect_is_host, &
       & z_vect_is_dev, z_vect_is_sync, z_vect_set_host, &
       & z_vect_set_dev, z_vect_set_sync, &
       & z_vect_set_remote_build, z_is_remote_build, &
       & z_vect_set_dupl, z_get_dupl, z_vect_set_nrmv, z_get_nrmv

  private ::  z_vect_dot_v, z_vect_dot_a, z_vect_axpby_v, z_vect_axpby_a, &
       & z_vect_mlt_v, z_vect_mlt_a, z_vect_mlt_a_2, z_vect_mlt_v_2, &
       & z_vect_mlt_va, z_vect_mlt_av, z_vect_scal, z_vect_absval1, &
       & z_vect_absval2, z_vect_nrm2, z_vect_amax, z_vect_asum


  class(psb_z_base_vect_type), allocatable, target,&
       & save, private :: psb_z_base_vect_default

  interface psb_set_vect_default
    module procedure psb_z_set_vect_default
  end interface psb_set_vect_default

  interface psb_get_vect_default
    module procedure psb_z_get_vect_default
  end interface psb_get_vect_default


contains

  function z_vect_get_dupl(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    if (allocated(x%v)) then 
      res = x%v%get_dupl()
    else
      res = psb_dupl_null_
    end if
  end function z_vect_get_dupl

  subroutine z_vect_set_dupl(x,val)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if (allocated(x%v)) then 
      if (present(val)) then
        call x%v%set_dupl(val)
      else
        call x%v%set_dupl(psb_dupl_def_)
      end if
    end if
  end subroutine z_vect_set_dupl

  function z_vect_get_ncfs(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    if (allocated(x%v)) then 
      res = x%v%get_ncfs()
    else
      res = 0
    end if
  end function z_vect_get_ncfs

  subroutine z_vect_set_ncfs(x,val)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if (allocated(x%v)) then 
      if (present(val)) then
        call x%v%set_ncfs(val)
      else
        call x%v%set_ncfs(0)
      end if
    end if
  end subroutine z_vect_set_ncfs

  function z_vect_get_state(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    if (allocated(x%v)) then 
      res = x%v%get_state()
    else
      res = psb_vect_null_
    end if
  end function z_vect_get_state

  function z_vect_is_null(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    logical :: res
    res = (x%get_state() == psb_vect_null_)
  end function z_vect_is_null

  function z_vect_is_bld(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    logical :: res
    res = (x%get_state() == psb_vect_bld_)
  end function z_vect_is_bld

  function z_vect_is_upd(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    logical :: res
    res = (x%get_state() == psb_vect_upd_)
  end function z_vect_is_upd

  function z_vect_is_asb(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    logical :: res
    res = (x%get_state() == psb_vect_asb_)
  end function z_vect_is_asb

  subroutine  z_vect_set_state(n,x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: n
    if (allocated(x%v)) then 
      call x%v%set_state(n)
    end if
  end subroutine z_vect_set_state


  subroutine  z_vect_set_null(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_null_)
  end subroutine z_vect_set_null

  subroutine  z_vect_set_bld(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_bld_)
  end subroutine z_vect_set_bld

  subroutine  z_vect_set_upd(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_upd_)
  end subroutine z_vect_set_upd

  subroutine  z_vect_set_asb(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    call x%set_state(psb_vect_asb_)
  end subroutine z_vect_set_asb

  function z_vect_get_nrmv(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    res = x%nrmv
  end function z_vect_get_nrmv

  subroutine z_vect_set_nrmv(x,val)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: val

    x%nrmv = val
  end subroutine z_vect_set_nrmv

  function z_vect_is_remote_build(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    logical :: res
    res = (x%remote_build == psb_matbld_remote_)
  end function z_vect_is_remote_build

  subroutine z_vect_set_remote_build(x,val)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if (present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine z_vect_set_remote_build
        
  subroutine  psb_z_set_vect_default(v)
    implicit none
    class(psb_z_base_vect_type), intent(in) :: v

    if (allocated(psb_z_base_vect_default)) then
      deallocate(psb_z_base_vect_default)
    end if
    allocate(psb_z_base_vect_default, mold=v)

  end subroutine psb_z_set_vect_default

  function psb_z_get_vect_default(v) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: v
    class(psb_z_base_vect_type), pointer :: res

    res => psb_z_get_base_vect_default()

  end function psb_z_get_vect_default

  subroutine  psb_z_clear_vect_default()
    implicit none

    if (allocated(psb_z_base_vect_default)) then
      deallocate(psb_z_base_vect_default)
    end if

  end subroutine psb_z_clear_vect_default

  function psb_z_get_base_vect_default() result(res)
    implicit none
    class(psb_z_base_vect_type), pointer :: res

    if (.not.allocated(psb_z_base_vect_default)) then
      allocate(psb_z_base_vect_type :: psb_z_base_vect_default)
    end if

    res => psb_z_base_vect_default

  end function psb_z_get_base_vect_default

  subroutine z_vect_clone(x,y,info)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    call y%free(info)
    if ((info==0).and.allocated(x%v)) then
      !
      ! Using sourced allocation here creates
      ! problems with handling of memory allocated
      ! elsewhere (e.g. accelerators), hence delegation
      ! to %bld method
      ! 
      call y%bld(x%get_vect(),mold=x%v)
    end if
  end subroutine z_vect_clone

  subroutine z_vect_bld_x(x,invect,mold,scratch)
    complex(psb_dpk_), intent(in)          :: invect(:)
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional        :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    if (present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    info = psb_success_
    if (allocated(x%v)) &
         & call x%free(info)

    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(x%v,stat=info, mold=psb_z_get_base_vect_default())
    endif

    if (info == psb_success_) call x%v%bld(invect,scratch=scratch_)

  end subroutine z_vect_bld_x


  subroutine z_vect_bld_mn(x,n,mold,scratch)
    integer(psb_mpk_), intent(in) :: n
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional        :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info
    class(psb_z_base_vect_type), pointer :: mld
    if (present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    info = psb_success_
    if (allocated(x%v)) &
         & call x%free(info)

    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(x%v,stat=info, mold=psb_z_get_base_vect_default())
    endif
    if (info == psb_success_) call x%v%bld(n,scratch=scratch_)

  end subroutine z_vect_bld_mn

  subroutine z_vect_bld_en(x,n,mold,scratch)
    integer(psb_epk_), intent(in) :: n
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_base_vect_type), intent(in), optional :: mold
    logical, intent(in), optional        :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    info = psb_success_
    if (present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    if (allocated(x%v)) &
         & call x%free(info)

    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(x%v,stat=info, mold=psb_z_get_base_vect_default())
    endif
    if (info == psb_success_) call x%v%bld(n,scratch=scratch_)

  end subroutine z_vect_bld_en

  function  z_vect_get_vect(x,n) result(res)
    class(psb_z_vect_type), intent(inout)  :: x
    complex(psb_dpk_), allocatable                 :: res(:)
    integer(psb_ipk_) :: info
    integer(psb_ipk_), optional :: n

    if (allocated(x%v)) then
      res = x%v%get_vect(n)
    end if
  end function z_vect_get_vect

  subroutine z_vect_set_scal(x,val,first,last)
    class(psb_z_vect_type), intent(inout)  :: x
    complex(psb_dpk_), intent(in) :: val
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if (allocated(x%v)) call x%v%set(val,first,last)

  end subroutine z_vect_set_scal

  subroutine z_vect_set_vect(x,val,first,last)
    class(psb_z_vect_type), intent(inout) :: x
    complex(psb_dpk_), intent(in)         :: val(:)
    integer(psb_ipk_), optional :: first, last

    integer(psb_ipk_) :: info
    if (allocated(x%v)) call x%v%set(val,first,last)

  end subroutine z_vect_set_vect

  subroutine z_vect_check_addr(x)
    class(psb_z_vect_type), intent(inout) :: x

    integer(psb_ipk_) :: info
    if (allocated(x%v)) call x%v%check_addr()

  end subroutine z_vect_check_addr

  function constructor(x) result(this)
    complex(psb_dpk_)   :: x(:)
    type(psb_z_vect_type) :: this
    integer(psb_ipk_) :: info

    call this%bld(x)
    call this%asb(size(x,kind=psb_ipk_),info)

  end function constructor


  function size_const(n) result(this)
    integer(psb_ipk_), intent(in) :: n
    type(psb_z_vect_type) :: this
    integer(psb_ipk_) :: info

    call this%bld(n)
    call this%asb(n,info)

  end function size_const

  function z_vect_get_nrows(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    res = 0
    if (allocated(x%v)) res = x%v%get_nrows()
  end function z_vect_get_nrows

  function z_vect_sizeof(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    integer(psb_epk_) :: res
    res = 0
    if (allocated(x%v)) res = x%v%sizeof()
  end function z_vect_sizeof

  function z_vect_get_fmt(x) result(res)
    implicit none
    class(psb_z_vect_type), intent(in) :: x
    character(len=5) :: res
    res = 'NULL'
    if (allocated(x%v)) res = x%v%get_fmt()
  end function z_vect_get_fmt

  subroutine z_vect_all(n, x, info, mold)

    implicit none
    integer(psb_ipk_), intent(in)           :: n
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)      :: info
    class(psb_z_base_vect_type), intent(in), optional :: mold

    if (allocated(x%v)) &
         & call x%free(info)

    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(psb_z_base_vect_type :: x%v,stat=info)
    endif
    if (info == 0) then
      call x%v%all(n,info)
    else
      info = psb_err_alloc_dealloc_
    end if
    call x%set_bld()
  end subroutine z_vect_all

  subroutine z_vect_reinit(x, info, clear)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)      :: info
    logical, intent(in), optional       :: clear

    if (allocated(x%v)) call x%v%reinit(info,clear)
    call x%set_upd()

  end subroutine z_vect_reinit
 
  subroutine z_vect_reall(n, x, info)

    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = 0
    if (.not.allocated(x%v)) &
         & call x%all(n,info)
    if (info == 0) &
         & call x%asb(n,info)

  end subroutine z_vect_reall

  subroutine z_vect_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)    :: x

    if (allocated(x%v)) call x%v%zero()

  end subroutine z_vect_zero

  subroutine z_vect_asb(n, x, info, scratch)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    logical, intent(in), optional        :: scratch

    if (allocated(x%v)) then
      call x%v%asb(n,info,scratch=scratch)
      call x%set_asb()
    end if
  end subroutine z_vect_asb

  subroutine z_vect_gthab(n,idx,alpha,x,beta,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) :: alpha, beta, y(:)
    class(psb_z_vect_type) :: x

    if (allocated(x%v)) &
         &  call x%v%gth(n,idx,alpha,beta,y)

  end subroutine z_vect_gthab

  subroutine z_vect_gthzv(n,idx,x,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) ::  y(:)
    class(psb_z_vect_type) :: x

    if (allocated(x%v)) &
         &  call x%v%gth(n,idx,y)

  end subroutine z_vect_gthzv

  subroutine z_vect_sctb(n,idx,x,beta,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) :: beta, x(:)
    class(psb_z_vect_type) :: y

    if (allocated(y%v)) &
         &  call y%v%sct(n,idx,x,beta)

  end subroutine z_vect_sctb

  subroutine z_vect_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = 0
    if (allocated(x%v)) then
      call x%v%free(info)
      if (info == 0) deallocate(x%v,stat=info)
    end if

  end subroutine z_vect_free

  subroutine z_vect_ins_a(n,irl,val,x,maxr,info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: n, maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    complex(psb_dpk_), intent(in)        :: val(:)
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, dupl

    info = 0
    if (.not.allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call  x%v%ins(n,irl,val,dupl,maxr,info)

  end subroutine z_vect_ins_a

  subroutine z_vect_ins_v(n,irl,val,x,maxr,info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: n, maxr
    class(psb_i_vect_type), intent(inout)       :: irl
    class(psb_z_vect_type), intent(inout)       :: val
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, dupl

    info = 0
    if (.not.(allocated(x%v).and.allocated(irl%v).and.allocated(val%v))) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call  x%v%ins(n,irl%v,val%v,dupl,maxr,info)

  end subroutine z_vect_ins_v


  subroutine z_vect_cnv(x,mold)
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_base_vect_type), intent(in), optional :: mold
    class(psb_z_base_vect_type), allocatable :: tmp

    integer(psb_ipk_) :: info

    info = psb_success_
    if (present(mold)) then
      allocate(tmp,stat=info,mold=mold)
    else
      allocate(tmp,stat=info,mold=psb_z_get_base_vect_default())
    end if
    if (allocated(x%v)) then
      if (allocated(x%v%v)) then 
        call x%v%sync()
        if (info == psb_success_) call tmp%bld(x%v%v)
        call x%v%base_cpy(tmp)
        call x%v%free(info)
      endif
    end if
    call move_alloc(tmp,x%v)

  end subroutine z_vect_cnv


  subroutine z_vect_sync(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    if (allocated(x%v)) &
         & call x%v%sync()

  end subroutine z_vect_sync

  subroutine z_vect_set_sync(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    if (allocated(x%v)) &
         & call x%v%set_sync()

  end subroutine z_vect_set_sync

  subroutine z_vect_set_host(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    if (allocated(x%v)) &
         & call x%v%set_host()

  end subroutine z_vect_set_host

  subroutine z_vect_set_dev(x)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x

    if (allocated(x%v)) &
         & call x%v%set_dev()

  end subroutine z_vect_set_dev

  function z_vect_is_sync(x) result(res)
    implicit none
    logical :: res
    class(psb_z_vect_type), intent(inout) :: x

    res = .true.
    if (allocated(x%v)) &
         & res = x%v%is_sync()

  end function z_vect_is_sync

  function z_vect_is_host(x) result(res)
    implicit none
    logical :: res
    class(psb_z_vect_type), intent(inout) :: x

    res = .true.
    if (allocated(x%v)) &
         & res = x%v%is_host()

  end function z_vect_is_host

  function z_vect_is_dev(x) result(res)
    implicit none
    logical :: res
    class(psb_z_vect_type), intent(inout) :: x

    res = .false.
    if (allocated(x%v)) &
         & res =  x%v%is_dev()

  end function z_vect_is_dev


  function z_vect_get_entry(x,index) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)        :: index
    complex(psb_dpk_) :: res
    res = zzero
    if (allocated(x%v)) res = x%v%get_entry(index)
  end function z_vect_get_entry

  subroutine z_vect_set_entry(x,index,val)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)        :: index
    complex(psb_dpk_) :: val
    if (allocated(x%v)) call x%v%set_entry(index,val)
  end subroutine z_vect_set_entry

  function z_vect_dot_v(n,x,y) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(in)           :: n
    complex(psb_dpk_)                :: res

    res = zzero
    if (allocated(x%v).and.allocated(y%v)) &
         & res = x%v%dot(n,y%v)

  end function z_vect_dot_v

  subroutine z_vect_dot3v(n,x,y1,y2,res,y3)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x, y1, y2
    integer(psb_ipk_), intent(in)           :: n
    complex(psb_dpk_), intent(out)             :: res(:)
    class(psb_z_vect_type), intent(inout), optional :: y3

    res = zzero
    if (.not.(allocated(x%v).and.allocated(y1%v).and.allocated(y2%v))) return
    if (present(y3)) then
      if (.not.allocated(y3%v)) return
      call x%v%dot3v(n,y1%v,y2%v,res,y3%v)
    else
      call x%v%dot3v(n,y1%v,y2%v,res)
    end if

  end subroutine z_vect_dot3v

  function z_vect_dot_a(n,x,y) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    complex(psb_dpk_), intent(in)    :: y(:)
    integer(psb_ipk_), intent(in)           :: n
    complex(psb_dpk_)                :: res

    res = zzero
    if (allocated(x%v)) &
         & res = x%v%dot_a(n,y)

  end function z_vect_dot_a

  subroutine z_vect_axpby_v(m,alpha, x, beta, y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    complex(psb_dpk_), intent (in)       :: alpha, beta
    integer(psb_ipk_), intent(out)              :: info

    if (allocated(x%v).and.allocated(y%v)) then
      call y%v%axpby(m,alpha,x%v,beta,info)
    else
      info = psb_err_invalid_vect_state_
    end if

  end subroutine z_vect_axpby_v

  subroutine z_vect_axpby_v2(m,alpha, x, beta, y, z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)            :: m
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    complex(psb_dpk_), intent (in)             :: alpha, beta
    integer(psb_ipk_), intent(out)           :: info

    if (allocated(x%v).and.allocated(y%v)) then
      call z%v%axpby(m,alpha,x%v,beta,y%v,info)
    else
      info = psb_err_invalid_vect_state_
    end if

  end subroutine z_vect_axpby_v2

  subroutine z_vect_axpby_a(m,alpha, x, beta, y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)        :: x(:)
    class(psb_z_vect_type), intent(inout)  :: y
    complex(psb_dpk_), intent (in)       :: alpha, beta
    integer(psb_ipk_), intent(out)              :: info

    if (allocated(y%v)) &
         & call y%v%axpby(m,alpha,x,beta,info)

  end subroutine z_vect_axpby_a

  subroutine z_vect_axpby_a2(m,alpha, x, beta, y, z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                 :: x(:)
    complex(psb_dpk_), intent(in)                 :: y(:)
    class(psb_z_vect_type), intent(inout)     :: z
    complex(psb_dpk_), intent (in)       :: alpha, beta
    integer(psb_ipk_), intent(out)              :: info

    if (allocated(z%v)) &
         & call z%v%axpby(m,alpha,x,beta,y,info)

  end subroutine z_vect_axpby_a2

  subroutine z_vect_upd_xyz(m,alpha,beta,gamma,delta,x, y, z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)            :: m
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    complex(psb_dpk_), intent (in)     :: alpha, beta, gamma, delta
    integer(psb_ipk_), intent(out)   :: info

    if (allocated(z%v)) &
         call z%v%upd_xyz(m,alpha,beta,gamma,delta,x%v,y%v,info)
    
  end subroutine z_vect_upd_xyz

  subroutine z_vect_xyzw(m,a,b,c,d,e,f,x, y, z, w, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)            :: m
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    class(psb_z_vect_type), intent(inout)  :: w
    complex(psb_dpk_), intent (in)     :: a, b, c, d, e, f
    integer(psb_ipk_), intent(out)   :: info

    if (allocated(w%v)) &
         call w%v%xyzw(m,a,b,c,d,e,f,x%v,y%v,z%v,info)
    
  end subroutine z_vect_xyzw


  subroutine z_vect_mlt_v(x, y, info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(x%v).and.allocated(y%v)) &
         & call y%v%mlt(x%v,info)

  end subroutine z_vect_mlt_v

  subroutine z_vect_mlt_a(x, y, info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)        :: x(:)
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n


    info = 0
    if (allocated(y%v)) &
         & call y%v%mlt(x,info)

  end subroutine z_vect_mlt_a


  subroutine z_vect_mlt_a_2(alpha,x,y,beta,z,info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)         :: alpha,beta
    complex(psb_dpk_), intent(in)         :: y(:)
    complex(psb_dpk_), intent(in)         :: x(:)
    class(psb_z_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)                  :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(z%v)) &
         & call z%v%mlt(alpha,x,y,beta,info)

  end subroutine z_vect_mlt_a_2

  subroutine z_vect_mlt_v_2(alpha,x,y,beta,z,info,conjgx,conjgy)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)          :: alpha,beta
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)                   :: info
    character(len=1), intent(in), optional :: conjgx, conjgy

    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(x%v).and.allocated(y%v).and.&
         & allocated(z%v)) &
         & call z%v%mlt(alpha,x%v,y%v,beta,info,conjgx,conjgy)

  end subroutine z_vect_mlt_v_2

  subroutine z_vect_mlt_av(alpha,x,y,beta,z,info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)        :: alpha,beta
    complex(psb_dpk_), intent(in)        :: x(:)
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(z%v).and.allocated(y%v)) &
         & call z%v%mlt(alpha,x,y%v,beta,info)

  end subroutine z_vect_mlt_av

  subroutine z_vect_mlt_va(alpha,x,y,beta,z,info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)        :: alpha,beta
    complex(psb_dpk_), intent(in)        :: y(:)
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0

    if (allocated(z%v).and.allocated(x%v)) &
         & call z%v%mlt(alpha,x%v,y,beta,info)

  end subroutine z_vect_mlt_va

  subroutine z_vect_div_v(x, y, info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(x%v).and.allocated(y%v)) &
         & call x%v%div(y%v,info)

  end subroutine z_vect_div_v

  subroutine z_vect_div_v2( x, y, z, info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(x%v).and.allocated(y%v).and.allocated(z%v)) &
         & call z%v%div(x%v,y%v,info)

  end subroutine z_vect_div_v2

  subroutine z_vect_div_v_check(x, y, info, flag)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = 0
    if (allocated(x%v).and.allocated(y%v)) &
         & call x%v%div(y%v,info,flag)

  end subroutine z_vect_div_v_check

  subroutine z_vect_div_v2_check(x, y, z, info, flag)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = 0
    if (allocated(x%v).and.allocated(y%v).and.allocated(z%v)) &
         & call z%v%div(x%v,y%v,info,flag)

  end subroutine z_vect_div_v2_check

  subroutine z_vect_div_a2(x, y, z, info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in) :: x(:)
    complex(psb_dpk_), intent(in)    :: y(:)
    class(psb_z_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(z%v)) &
         & call z%v%div(x,y,info)

  end subroutine z_vect_div_a2

  subroutine z_vect_div_a2_check(x, y, z, info,flag)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in) :: x(:)
    complex(psb_dpk_), intent(in)    :: y(:)
    class(psb_z_vect_type), intent(inout) :: z
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = 0
    if (allocated(z%v)) &
         & call z%v%div(x,y,info,flag)

  end subroutine z_vect_div_a2_check

  subroutine z_vect_inv_v(x, y, info)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(x%v).and.allocated(y%v)) &
         & call y%v%inv(x%v,info)

  end subroutine z_vect_inv_v

  subroutine z_vect_inv_v_check(x, y, info, flag)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = 0
    if (allocated(x%v).and.allocated(y%v)) &
         & call y%v%inv(x%v,info,flag)

  end subroutine z_vect_inv_v_check

  subroutine z_vect_inv_a2(x, y, info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(inout) :: x(:)
    class(psb_z_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n

    info = 0
    if (allocated(y%v)) &
         & call y%v%inv(x,info)

  end subroutine z_vect_inv_a2

  subroutine z_vect_inv_a2_check(x, y, info,flag)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(inout) :: x(:)
    class(psb_z_vect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)              :: info
    integer(psb_ipk_) :: i, n
    logical, intent(in) :: flag

    info = 0
    if (allocated(y%v)) &
         & call y%v%inv(x,info,flag)

  end subroutine z_vect_inv_a2_check

  subroutine z_vect_acmp_a2(x,c,z,info)
    use psi_serial_mod
    implicit none
    real(psb_dpk_), intent(in)              :: c
    complex(psb_dpk_), intent(inout)           :: x(:)
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)           :: info

    info = 0
    if (allocated(z%v)) &
         & call z%acmp(x,c,info)

  end subroutine z_vect_acmp_a2

  subroutine z_vect_acmp_v2(x,c,z,info)
    use psi_serial_mod
    implicit none
    real(psb_dpk_), intent(in)              :: c
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)           :: info

    info = 0
    if (allocated(x%v).and.allocated(z%v)) &
         & call z%v%acmp(x%v,c,info)

  end subroutine z_vect_acmp_v2

  subroutine z_vect_scal(alpha, x)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout)  :: x
    complex(psb_dpk_), intent (in)       :: alpha

    if (allocated(x%v)) call x%v%scal(alpha)

  end subroutine z_vect_scal

  subroutine z_vect_absval1(x)
    class(psb_z_vect_type), intent(inout)  :: x

    if (allocated(x%v)) &
         &  call x%v%absval()

  end subroutine z_vect_absval1

  subroutine z_vect_absval2(x,y)
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: y

    if (allocated(x%v)) then
      if (.not.allocated(y%v))  call y%bld(psb_size(x%v%v))
      call x%v%absval(y%v)
    end if
  end subroutine z_vect_absval2

  function z_vect_nrm2(n,x) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)           :: n
    real(psb_dpk_)                :: res

    if (allocated(x%v)) then
      res = x%v%nrm2(n)
    else
      res = dzero
    end if

  end function z_vect_nrm2

  function z_vect_nrm2_weight(n,x,w,aux) result(res)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_vect_type), intent(inout) :: w
    class(psb_z_vect_type), intent(inout), optional :: aux
    integer(psb_ipk_), intent(in)           :: n
    real(psb_dpk_)                        :: res
    integer(psb_ipk_)                       :: info

    ! Temp vectors
    type(psb_z_vect_type) :: wtemp

    info = 0
    if( allocated(w%v) ) then
      if (.not.present(aux)) then
        allocate(wtemp%v, mold=w%v)
        call wtemp%v%bld(w%get_vect())
      else
        call psb_geaxpby(n,zone,w%v%v,zzero,aux%v%v,info)
      end if
    else
      info = -1
    end if
    if (info /= 0 ) then
      res = -done
      return
    end if

    if (allocated(x%v)) then
      if (.not.present(aux)) then
        call wtemp%v%mlt(x%v,info)
        res = wtemp%v%nrm2(n)
      else
        call aux%v%mlt(x%v,info)
        res = aux%v%nrm2(n)
      end if
    else
      res = dzero
    end if

    if (.not.present(aux)) then
      call wtemp%free(info)
    end if

  end function z_vect_nrm2_weight
 
  function z_vect_nrm2_weight_mask(n,x,w,id,info,aux) result(res)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    class(psb_z_vect_type), intent(inout) :: w
    class(psb_z_vect_type), intent(inout) :: id
    integer(psb_ipk_), intent(in)           :: n
    real(psb_dpk_)                        :: res
    integer(psb_ipk_), intent(out)          :: info
    class(psb_z_vect_type), intent(inout), optional :: aux

    ! Temp vectors
    type(psb_z_vect_type) :: wtemp

    info = 0 
    if( allocated(w%v) ) then
      if (.not.present(aux)) then
        allocate(wtemp%v, mold=w%v)
        call wtemp%v%bld(w%get_vect())
      else
        call psb_geaxpby(n,zone,w%v%v,zzero,aux%v%v,info)
      end if
    else
      info = -1
    end if
    if (info /= 0 ) then
      res = -done
      return
    end if


    if (allocated(x%v).and.allocated(id%v)) then
      if (.not.present(aux)) then
        where( abs(id%v%v) <= dzero) wtemp%v%v = dzero
        call wtemp%set_host()
        call wtemp%v%mlt(x%v,info)
        res = wtemp%v%nrm2(n)
      else
        where( abs(id%v%v) <= dzero) aux%v%v = dzero
        call aux%set_host()
        call aux%v%mlt(x%v,info)
        res = aux%v%nrm2(n)
      end if
    else
      res = dzero
    end if

    if (.not.present(aux)) then
      call wtemp%free(info)
    end if

  end function z_vect_nrm2_weight_mask

  function z_vect_amax(n,x) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)           :: n
    real(psb_dpk_)                :: res

    if (allocated(x%v)) then
      res = x%v%amax(n)
    else
      res = dzero
    end if

  end function z_vect_amax


  function z_vect_asum(n,x) result(res)
    implicit none
    class(psb_z_vect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)           :: n
    real(psb_dpk_)                :: res

    if (allocated(x%v)) then
      res = x%v%asum(n)
    else
      res = dzero
    end if

  end function z_vect_asum



  subroutine z_vect_addconst_a2(x,b,z,info)
    use psi_serial_mod
    implicit none
    real(psb_dpk_), intent(in)             :: b
    complex(psb_dpk_), intent(inout)           :: x(:)
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)           :: info

    info = 0
    if (allocated(z%v)) &
         & call z%addconst(x,b,info)

  end subroutine z_vect_addconst_a2

  subroutine z_vect_addconst_v2(x,b,z,info)
    use psi_serial_mod
    implicit none
    real(psb_dpk_), intent(in)             :: b
    class(psb_z_vect_type), intent(inout)  :: x
    class(psb_z_vect_type), intent(inout)  :: z
    integer(psb_ipk_), intent(out)           :: info

    info = 0
    if (allocated(x%v).and.allocated(z%v)) &
         & call z%v%addconst(x%v,b,info)

  end subroutine z_vect_addconst_v2

end module psb_z_vect_mod


module psb_z_multivect_mod

  use psb_z_base_multivect_mod
  use psb_const_mod
  use psb_i_vect_mod


  !private

  type psb_z_multivect_type
    class(psb_z_base_multivect_type), allocatable :: v
    integer(psb_ipk_) :: nrmv = 0
    integer(psb_ipk_) :: remote_build=psb_matbld_noremote_
    integer(psb_ipk_) :: dupl = psb_dupl_add_
    complex(psb_dpk_), allocatable :: rmtv(:,:)
  contains
    procedure, pass(x) :: get_nrows => z_mvect_get_nrows
    procedure, pass(x) :: get_ncols => z_mvect_get_ncols
    procedure, pass(x) :: sizeof   => z_mvect_sizeof
    procedure, pass(x) :: get_fmt  => z_mvect_get_fmt
    procedure, pass(x) :: is_remote_build => z_mvect_is_remote_build
    procedure, pass(x) :: set_remote_build => z_mvect_set_remote_build
    procedure, pass(x) :: get_dupl => z_mvect_get_dupl
    procedure, pass(x) :: set_dupl => z_mvect_set_dupl

    procedure, pass(x) :: all      => z_mvect_all
    procedure, pass(x) :: reall    => z_mvect_reall
    procedure, pass(x) :: zero     => z_mvect_zero
    procedure, pass(x) :: asb      => z_mvect_asb
    procedure, pass(x) :: sync     => z_mvect_sync
    procedure, pass(x) :: free     => z_mvect_free
    procedure, pass(x) :: ins      => z_mvect_ins
    procedure, pass(x) :: bld_x    => z_mvect_bld_x
    procedure, pass(x) :: bld_n    => z_mvect_bld_n
    generic, public    :: bld      => bld_x, bld_n
    procedure, pass(x) :: get_vect => z_mvect_get_vect
    procedure, pass(x) :: cnv      => z_mvect_cnv
    procedure, pass(x) :: set_scal => z_mvect_set_scal
    procedure, pass(x) :: set_vect => z_mvect_set_vect
    generic, public    :: set      => set_vect, set_scal
    procedure, pass(x) :: clone    => z_mvect_clone
    procedure, pass(x) :: gthab    => z_mvect_gthab
    procedure, pass(x) :: gthzv    => z_mvect_gthzv
    procedure, pass(x) :: gthzv_x  => z_mvect_gthzv_x
    generic, public    :: gth      => gthab, gthzv
    procedure, pass(y) :: sctb     => z_mvect_sctb
    procedure, pass(y) :: sctb_x   => z_mvect_sctb_x
    generic, public    :: sct      => sctb, sctb_x
!!$    procedure, pass(x) :: dot_v    => z_mvect_dot_v
!!$    procedure, pass(x) :: dot_a    => z_mvect_dot_a
!!$    generic, public    :: dot      => dot_v, dot_a
!!$    procedure, pass(y) :: axpby_v  => z_mvect_axpby_v
!!$    procedure, pass(y) :: axpby_a  => z_mvect_axpby_a
!!$    generic, public    :: axpby    => axpby_v, axpby_a
!!$    procedure, pass(y) :: mlt_v    => z_mvect_mlt_v
!!$    procedure, pass(y) :: mlt_a    => z_mvect_mlt_a
!!$    procedure, pass(z) :: mlt_a_2  => z_mvect_mlt_a_2
!!$    procedure, pass(z) :: mlt_v_2  => z_mvect_mlt_v_2
!!$    procedure, pass(z) :: mlt_va   => z_mvect_mlt_va
!!$    procedure, pass(z) :: mlt_av   => z_mvect_mlt_av
!!$    generic, public    :: mlt      => mlt_v, mlt_a, mlt_a_2,&
!!$         & mlt_v_2, mlt_av, mlt_va
!!$    procedure, pass(x) :: scal     => z_mvect_scal
!!$    procedure, pass(x) :: nrm2     => z_mvect_nrm2
!!$    procedure, pass(x) :: amax     => z_mvect_amax
!!$    procedure, pass(x) :: asum     => z_mvect_asum
  end type psb_z_multivect_type

  public  :: psb_z_multivect, psb_z_multivect_type,&
       & psb_set_multivect_default, psb_get_multivect_default, &
       & psb_z_base_multivect_type

  private
  interface psb_z_multivect
    module procedure constructor, size_const
  end interface psb_z_multivect

  class(psb_z_base_multivect_type), allocatable, target,&
       & save, private :: psb_z_base_multivect_default

  interface psb_set_multivect_default
    module procedure psb_z_set_multivect_default
  end interface psb_set_multivect_default

  interface psb_get_multivect_default
    module procedure psb_z_get_multivect_default
  end interface psb_get_multivect_default


contains

  
  function z_mvect_get_dupl(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    res = x%dupl
  end function z_mvect_get_dupl

  subroutine z_mvect_set_dupl(x,val)
    implicit none
    class(psb_z_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if (present(val)) then
      x%dupl = val
    else
      x%dupl = psb_dupl_def_
    end if
  end subroutine z_mvect_set_dupl
        

  function z_mvect_is_remote_build(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    logical :: res
    res = (x%remote_build == psb_matbld_remote_)
  end function z_mvect_is_remote_build

  subroutine z_mvect_set_remote_build(x,val)
    implicit none
    class(psb_z_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in), optional :: val

    if (present(val)) then
      x%remote_build = val
    else
      x%remote_build = psb_matbld_remote_
    end if
  end subroutine z_mvect_set_remote_build
        

  subroutine  psb_z_set_multivect_default(v)
    implicit none
    class(psb_z_base_multivect_type), intent(in) :: v

    if (allocated(psb_z_base_multivect_default)) then
      deallocate(psb_z_base_multivect_default)
    end if
    allocate(psb_z_base_multivect_default, mold=v)

  end subroutine psb_z_set_multivect_default

  function psb_z_get_multivect_default(v) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: v
    class(psb_z_base_multivect_type), pointer :: res

    res => psb_z_get_base_multivect_default()

  end function psb_z_get_multivect_default


  function psb_z_get_base_multivect_default() result(res)
    implicit none
    class(psb_z_base_multivect_type), pointer :: res

    if (.not.allocated(psb_z_base_multivect_default)) then
      allocate(psb_z_base_multivect_type :: psb_z_base_multivect_default)
    end if

    res => psb_z_base_multivect_default

  end function psb_z_get_base_multivect_default


  subroutine z_mvect_clone(x,y,info)
    implicit none
    class(psb_z_multivect_type), intent(inout) :: x
    class(psb_z_multivect_type), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    call y%free(info)
    if ((info==0).and.allocated(x%v)) then
      call y%bld_x(x%get_vect(),mold=x%v)
    end if
  end subroutine z_mvect_clone

  subroutine z_mvect_bld_x(x,invect,mold)
    complex(psb_dpk_), intent(in)          :: invect(:,:)
    class(psb_z_multivect_type), intent(out) :: x
    class(psb_z_base_multivect_type), intent(in), optional :: mold
    integer(psb_ipk_) :: info
    class(psb_z_base_multivect_type), pointer :: mld

    info = psb_success_
    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(x%v,stat=info, mold=psb_z_get_base_multivect_default())
    endif

    if (info == psb_success_) call x%v%bld(invect)

  end subroutine z_mvect_bld_x


  subroutine z_mvect_bld_n(x,m,n,mold,scratch)
    integer(psb_ipk_), intent(in) :: m,n
    class(psb_z_multivect_type), intent(out) :: x
    class(psb_z_base_multivect_type), intent(in), optional :: mold
    integer(psb_ipk_) :: info
    logical, intent(in), optional        :: scratch
    
    info = psb_success_
    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(x%v,stat=info, mold=psb_z_get_base_multivect_default())
    endif
    if (info == psb_success_) call x%v%bld(m,n,scratch=scratch)

  end subroutine z_mvect_bld_n

  function  z_mvect_get_vect(x) result(res)
    class(psb_z_multivect_type), intent(inout)  :: x
    complex(psb_dpk_), allocatable                 :: res(:,:)
    integer(psb_ipk_) :: info

    if (allocated(x%v)) then
      res = x%v%get_vect()
    end if
  end function z_mvect_get_vect

  subroutine z_mvect_set_scal(x,val)
    class(psb_z_multivect_type), intent(inout)  :: x
    complex(psb_dpk_), intent(in) :: val

    integer(psb_ipk_) :: info
    if (allocated(x%v)) call x%v%set(val)

  end subroutine z_mvect_set_scal

  subroutine z_mvect_set_vect(x,val)
    class(psb_z_multivect_type), intent(inout) :: x
    complex(psb_dpk_), intent(in)         :: val(:,:)

    integer(psb_ipk_) :: info
    if (allocated(x%v)) call x%v%set(val)

  end subroutine z_mvect_set_vect


  function constructor(x) result(this)
    complex(psb_dpk_)   :: x(:,:)
    type(psb_z_multivect_type) :: this
    integer(psb_ipk_) :: info

    call this%bld_x(x)
    call this%asb(size(x,dim=1,kind=psb_ipk_),size(x,dim=2,kind=psb_ipk_),info)

  end function constructor


  function size_const(m,n) result(this)
    integer(psb_ipk_), intent(in) :: m,n
    type(psb_z_multivect_type) :: this
    integer(psb_ipk_) :: info

    call this%bld_n(m,n)
    call this%asb(m,n,info)

  end function size_const

  function z_mvect_get_nrows(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    integer(psb_ipk_)  :: res
    res = 0
    if (allocated(x%v)) res = x%v%get_nrows()
  end function z_mvect_get_nrows

  function z_mvect_get_ncols(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    integer(psb_ipk_) :: res
    res = 0
    if (allocated(x%v)) res = x%v%get_ncols()
  end function z_mvect_get_ncols

  function z_mvect_sizeof(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    integer(psb_epk_) :: res
    res = 0
    if (allocated(x%v)) res = x%v%sizeof()
  end function z_mvect_sizeof

  function z_mvect_get_fmt(x) result(res)
    implicit none
    class(psb_z_multivect_type), intent(in) :: x
    character(len=5) :: res
    res = 'NULL'
    if (allocated(x%v)) res = x%v%get_fmt()
  end function z_mvect_get_fmt

  subroutine z_mvect_all(m,n, x, info, mold)

    implicit none
    integer(psb_ipk_), intent(in)       :: m,n
    class(psb_z_multivect_type), intent(out) :: x
    class(psb_z_base_multivect_type), intent(in), optional :: mold
    integer(psb_ipk_), intent(out)      :: info

    if (present(mold)) then
      allocate(x%v,stat=info,mold=mold)
    else
      allocate(psb_z_base_multivect_type :: x%v,stat=info)
    endif
    if (info == 0) then
      call x%v%all(m,n,info)
    else
      info = psb_err_alloc_dealloc_
    end if

  end subroutine z_mvect_all

  subroutine z_mvect_reall(m,n, x, info)

    implicit none
    integer(psb_ipk_), intent(in)         :: m,n
    class(psb_z_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = 0
    if (.not.allocated(x%v)) &
         & call x%all(m,n,info)
    if (info == 0) &
         & call x%asb(m,n,info)

  end subroutine z_mvect_reall

  subroutine z_mvect_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_z_multivect_type), intent(inout)    :: x

    if (allocated(x%v)) call x%v%zero()

  end subroutine z_mvect_zero

  subroutine z_mvect_asb(m,n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)              :: m,n
    class(psb_z_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    if (allocated(x%v)) &
         & call x%v%asb(m,n,info)

  end subroutine z_mvect_asb

  subroutine z_mvect_sync(x)
    implicit none
    class(psb_z_multivect_type), intent(inout) :: x

    if (allocated(x%v)) &
         & call x%v%sync()

  end subroutine z_mvect_sync

  subroutine z_mvect_gthab(n,idx,alpha,x,beta,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) :: alpha, beta, y(:)
    class(psb_z_multivect_type) :: x

    if (allocated(x%v)) &
         &  call x%v%gth(n,idx,alpha,beta,y)

  end subroutine z_mvect_gthab

  subroutine z_mvect_gthzv(n,idx,x,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) ::  y(:)
    class(psb_z_multivect_type) :: x

    if (allocated(x%v)) &
         &  call x%v%gth(n,idx,y)

  end subroutine z_mvect_gthzv

  subroutine z_mvect_gthzv_x(i,n,idx,x,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: i
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_) ::  y(:)
    class(psb_z_multivect_type) :: x

    if (allocated(x%v)) &
         &  call x%v%gth(i,n,idx,y)

  end subroutine z_mvect_gthzv_x

  subroutine z_mvect_sctb(n,idx,x,beta,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: idx(:)
    complex(psb_dpk_) :: beta, x(:)
    class(psb_z_multivect_type) :: y

    if (allocated(y%v)) &
         &  call y%v%sct(n,idx,x,beta)

  end subroutine z_mvect_sctb

  subroutine z_mvect_sctb_x(i,n,idx,x,beta,y)
    use psi_serial_mod
    integer(psb_mpk_) :: n
    integer(psb_ipk_) :: i
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_) :: beta, x(:)
    class(psb_z_multivect_type) :: y

    if (allocated(y%v)) &
         &  call y%v%sct(i,n,idx,x,beta)

  end subroutine z_mvect_sctb_x

  subroutine z_mvect_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_z_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = 0
    if (allocated(x%v)) then
      call x%v%free(info)
      if (info == 0) deallocate(x%v,stat=info)
    end if

  end subroutine z_mvect_free

  subroutine z_mvect_ins(n,irl,val,x,maxr,info)
    use psi_serial_mod
    implicit none
    class(psb_z_multivect_type), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: n,maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    complex(psb_dpk_), intent(in)        :: val(:,:)
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, dupl

    info = 0
    if (.not.allocated(x%v)) then
      info = psb_err_invalid_vect_state_
      return
    end if
    dupl = x%get_dupl()
    call  x%v%ins(n,irl,val,dupl,maxr,info)

  end subroutine z_mvect_ins


  subroutine z_mvect_cnv(x,mold)
    class(psb_z_multivect_type), intent(inout) :: x
    class(psb_z_base_multivect_type), intent(in), optional :: mold
    class(psb_z_base_multivect_type), allocatable :: tmp
    integer(psb_ipk_) :: info

    if (present(mold)) then
      allocate(tmp,stat=info,mold=mold)
    else
      allocate(tmp,stat=info, mold=psb_z_get_base_multivect_default())
    endif
    if (allocated(x%v)) then
      call x%v%sync()
      if (info == psb_success_) call tmp%bld(x%v%v)
      call x%v%free(info)
    end if
    call move_alloc(tmp,x%v)
  end subroutine z_mvect_cnv


!!$  function z_mvect_dot_v(n,x,y) result(res)
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout) :: x, y
!!$    integer(psb_ipk_), intent(in)           :: n
!!$    complex(psb_dpk_)                :: res
!!$
!!$    res = zzero
!!$    if (allocated(x%v).and.allocated(y%v)) &
!!$         & res = x%v%dot(n,y%v)
!!$
!!$  end function z_mvect_dot_v
!!$
!!$  function z_mvect_dot_a(n,x,y) result(res)
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout) :: x
!!$    complex(psb_dpk_), intent(in)    :: y(:)
!!$    integer(psb_ipk_), intent(in)           :: n
!!$    complex(psb_dpk_)                :: res
!!$
!!$    res = zzero
!!$    if (allocated(x%v)) &
!!$         & res = x%v%dot(n,y)
!!$
!!$  end function z_mvect_dot_a
!!$
!!$  subroutine z_mvect_axpby_v(m,alpha, x, beta, y, info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    integer(psb_ipk_), intent(in)               :: m
!!$    class(psb_z_multivect_type), intent(inout)  :: x
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    complex(psb_dpk_), intent (in)       :: alpha, beta
!!$    integer(psb_ipk_), intent(out)              :: info
!!$
!!$    if (allocated(x%v).and.allocated(y%v)) then
!!$      call y%v%axpby(m,alpha,x%v,beta,info)
!!$    else
!!$      info = psb_err_invalid_mvect_state_
!!$    end if
!!$
!!$  end subroutine z_mvect_axpby_v
!!$
!!$  subroutine z_mvect_axpby_a(m,alpha, x, beta, y, info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    integer(psb_ipk_), intent(in)               :: m
!!$    complex(psb_dpk_), intent(in)        :: x(:)
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    complex(psb_dpk_), intent (in)       :: alpha, beta
!!$    integer(psb_ipk_), intent(out)              :: info
!!$
!!$    if (allocated(y%v)) &
!!$         & call y%v%axpby(m,alpha,x,beta,info)
!!$
!!$  end subroutine z_mvect_axpby_a
!!$
!!$
!!$  subroutine z_mvect_mlt_v(x, y, info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout)  :: x
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    integer(psb_ipk_), intent(out)              :: info
!!$    integer(psb_ipk_) :: i, n
!!$
!!$    info = 0
!!$    if (allocated(x%v).and.allocated(y%v)) &
!!$         & call y%v%mlt(x%v,info)
!!$
!!$  end subroutine z_mvect_mlt_v
!!$
!!$  subroutine z_mvect_mlt_a(x, y, info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    complex(psb_dpk_), intent(in)        :: x(:)
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    integer(psb_ipk_), intent(out)              :: info
!!$    integer(psb_ipk_) :: i, n
!!$
!!$
!!$    info = 0
!!$    if (allocated(y%v)) &
!!$         & call y%v%mlt(x,info)
!!$
!!$  end subroutine z_mvect_mlt_a
!!$
!!$
!!$  subroutine z_mvect_mlt_a_2(alpha,x,y,beta,z,info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    complex(psb_dpk_), intent(in)         :: alpha,beta
!!$    complex(psb_dpk_), intent(in)         :: y(:)
!!$    complex(psb_dpk_), intent(in)         :: x(:)
!!$    class(psb_z_multivect_type), intent(inout) :: z
!!$    integer(psb_ipk_), intent(out)                  :: info
!!$    integer(psb_ipk_) :: i, n
!!$
!!$    info = 0
!!$    if (allocated(z%v)) &
!!$         & call z%v%mlt(alpha,x,y,beta,info)
!!$
!!$  end subroutine z_mvect_mlt_a_2
!!$
!!$  subroutine z_mvect_mlt_v_2(alpha,x,y,beta,z,info,conjgx,conjgy)
!!$    use psi_serial_mod
!!$    implicit none
!!$    complex(psb_dpk_), intent(in)          :: alpha,beta
!!$    class(psb_z_multivect_type), intent(inout)  :: x
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    class(psb_z_multivect_type), intent(inout)  :: z
!!$    integer(psb_ipk_), intent(out)                   :: info
!!$    character(len=1), intent(in), optional :: conjgx, conjgy
!!$
!!$    integer(psb_ipk_) :: i, n
!!$
!!$    info = 0
!!$    if (allocated(x%v).and.allocated(y%v).and.&
!!$         & allocated(z%v)) &
!!$         & call z%v%mlt(alpha,x%v,y%v,beta,info,conjgx,conjgy)
!!$
!!$  end subroutine z_mvect_mlt_v_2
!!$
!!$  subroutine z_mvect_mlt_av(alpha,x,y,beta,z,info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    complex(psb_dpk_), intent(in)        :: alpha,beta
!!$    complex(psb_dpk_), intent(in)        :: x(:)
!!$    class(psb_z_multivect_type), intent(inout)  :: y
!!$    class(psb_z_multivect_type), intent(inout)  :: z
!!$    integer(psb_ipk_), intent(out)              :: info
!!$    integer(psb_ipk_) :: i, n
!!$
!!$    info = 0
!!$    if (allocated(z%v).and.allocated(y%v)) &
!!$         & call z%v%mlt(alpha,x,y%v,beta,info)
!!$
!!$  end subroutine z_mvect_mlt_av
!!$
!!$  subroutine z_mvect_mlt_va(alpha,x,y,beta,z,info)
!!$    use psi_serial_mod
!!$    implicit none
!!$    complex(psb_dpk_), intent(in)        :: alpha,beta
!!$    complex(psb_dpk_), intent(in)        :: y(:)
!!$    class(psb_z_multivect_type), intent(inout)  :: x
!!$    class(psb_z_multivect_type), intent(inout)  :: z
!!$    integer(psb_ipk_), intent(out)              :: info
!!$    integer(psb_ipk_) :: i, n
!!$
!!$    info = 0
!!$
!!$    if (allocated(z%v).and.allocated(x%v)) &
!!$         & call z%v%mlt(alpha,x%v,y,beta,info)
!!$
!!$  end subroutine z_mvect_mlt_va
!!$
!!$  subroutine z_mvect_scal(alpha, x)
!!$    use psi_serial_mod
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout)  :: x
!!$    complex(psb_dpk_), intent (in)       :: alpha
!!$
!!$    if (allocated(x%v)) call x%v%scal(alpha)
!!$
!!$  end subroutine z_mvect_scal
!!$
!!$
!!$  function z_mvect_nrm2(n,x) result(res)
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout) :: x
!!$    integer(psb_ipk_), intent(in)           :: n
!!$    real(psb_dpk_)                :: res
!!$
!!$    if (allocated(x%v)) then
!!$      res = x%v%nrm2(n)
!!$    else
!!$      res = dzero
!!$    end if
!!$
!!$  end function z_mvect_nrm2
!!$
!!$  function z_mvect_amax(n,x) result(res)
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout) :: x
!!$    integer(psb_ipk_), intent(in)           :: n
!!$    real(psb_dpk_)                :: res
!!$
!!$    if (allocated(x%v)) then
!!$      res = x%v%amax(n)
!!$    else
!!$      res = dzero
!!$    end if
!!$
!!$  end function z_mvect_amax
!!$
!!$  function z_mvect_asum(n,x) result(res)
!!$    implicit none
!!$    class(psb_z_multivect_type), intent(inout) :: x
!!$    integer(psb_ipk_), intent(in)           :: n
!!$    real(psb_dpk_)                :: res
!!$
!!$    if (allocated(x%v)) then
!!$      res = x%v%asum(n)
!!$    else
!!$      res = dzero
!!$    end if
!!$
!!$  end function z_mvect_asum

end module psb_z_multivect_mod

