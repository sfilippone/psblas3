!                Parallel Sparse BLAS   GPU plugin 
!      (C) Copyright 2013
!  
!                         Salvatore Filippone
!                         Alessandro Fanfarillo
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

module psb_z_cuda_vect_mod
  use iso_c_binding
  use psb_const_mod
  use psb_error_mod
  use psb_z_vect_mod
  use psb_cuda_env_mod
  use psb_i_vect_mod
  use psb_i_cuda_vect_mod
  use psb_i_vectordev_mod
  use psb_z_vectordev_mod

  integer(psb_ipk_), parameter, private :: is_host = -1
  integer(psb_ipk_), parameter, private :: is_sync = 0 
  integer(psb_ipk_), parameter, private :: is_dev  = 1 
  
  type, extends(psb_z_base_vect_type) :: psb_z_vect_cuda
    integer                     :: state      = is_host
    type(c_ptr)                 :: deviceVect = c_null_ptr
    complex(c_double_complex), allocatable :: pinned_buffer(:)
    type(c_ptr)                 :: dt_p_buf = c_null_ptr
    complex(c_double_complex), allocatable :: buffer(:)
    type(c_ptr)                 :: dt_buf = c_null_ptr
    integer                     :: dt_buf_sz = 0
    type(c_ptr)                 :: i_buf = c_null_ptr
    integer                     :: i_buf_sz = 0
    ! DC_BUF is the device buffer of the process for the halo exchange with
    ! CUDA-aware MPI. The vector holds it while DC_ON (see new_buffer)
    type(c_ptr) :: dc_buf = c_null_ptr
    logical     :: dc_on  = .false.
    ! Host COMBUF registered (pinned) for the UVA path, and its device alias;
    ! separate from DT_P_BUF, which aliases PINNED_BUFFER (gthzv_x/sctb_x)
    type(c_ptr) :: dt_c_buf = c_null_ptr
    logical     :: combuf_reg = .false.
  contains
    procedure, pass(x) :: get_nrows => z_cuda_get_nrows
    procedure, nopass  :: get_fmt   => z_cuda_get_fmt
    procedure, pass(x) :: all      => z_cuda_all
    procedure, pass(x) :: zero     => z_cuda_zero
    procedure, pass(x) :: asb_m    => z_cuda_asb_m
    procedure, pass(x) :: sync     => z_cuda_sync
    procedure, pass(x) :: sync_space => z_cuda_sync_space
    procedure, pass(x) :: bld_x    => z_cuda_bld_x
    procedure, pass(x) :: bld_mn   => z_cuda_bld_mn
    procedure, pass(x) :: free     => z_cuda_free
    procedure, pass(x) :: ins_a    => z_cuda_ins_a
    procedure, pass(x) :: ins_v    => z_cuda_ins_v
    procedure, pass(x) :: is_host  => z_cuda_is_host
    procedure, pass(x) :: is_dev   => z_cuda_is_dev
    procedure, pass(x) :: is_sync  => z_cuda_is_sync
    procedure, pass(x) :: set_host => z_cuda_set_host
    procedure, pass(x) :: set_dev  => z_cuda_set_dev
    procedure, pass(x) :: set_sync => z_cuda_set_sync
    procedure, pass(x) :: set_scal => z_cuda_set_scal
    !!$ procedure, pass(x) :: set_vect => z_cuda_set_vect
    procedure, pass(x) :: gthzv_x  => z_cuda_gthzv_x
    procedure, pass(y) :: sctb     => z_cuda_sctb
    procedure, pass(y) :: sctb_x   => z_cuda_sctb_x
    procedure, pass(x) :: gthzbuf  => z_cuda_gthzbuf
    procedure, pass(y) :: sctb_buf => z_cuda_sctb_buf
    procedure, pass(x) :: new_buffer   => z_cuda_new_buffer
    procedure, nopass  :: device_wait  => z_cuda_device_wait
    procedure, pass(x) :: free_buffer  => z_cuda_free_buffer
    procedure, pass(x) :: maybe_free_buffer  => z_cuda_maybe_free_buffer
    procedure, pass(x) :: check_addr  => z_cuda_check_addr
    procedure, pass(x) :: dev_comm          => z_cuda_dev_comm
    procedure, pass(x) :: comm_buf_ptr      => z_cuda_comm_buf_ptr
    procedure, pass(x) :: comm_buf_copy     => z_cuda_comm_buf_copy
    procedure, pass(x) :: dev_comm_reserve  => z_cuda_dev_comm_reserve
    procedure, pass(x) :: dot_v    => z_cuda_dot_v
    procedure, pass(x) :: dot_a    => z_cuda_dot_a
    procedure, pass(x) :: dot3v    => z_cuda_dot3v
    procedure, pass(y) :: axpby_v  => z_cuda_axpby_v
    procedure, pass(y) :: axpby_a  => z_cuda_axpby_a
    procedure, pass(z) :: upd_xyz  => z_cuda_upd_xyz
    procedure, pass(y) :: mlt_v    => z_cuda_mlt_v
    procedure, pass(y) :: mlt_a    => z_cuda_mlt_a
    procedure, pass(z) :: mlt_a_2  => z_cuda_mlt_a_2
    procedure, pass(z) :: mlt_v_2  => z_cuda_mlt_v_2
    procedure, pass(x) :: scal     => z_cuda_scal
    procedure, pass(x) :: nrm2     => z_cuda_nrm2
    procedure, pass(x) :: amax     => z_cuda_amax
    procedure, pass(x) :: asum     => z_cuda_asum
    procedure, pass(x) :: absval1  => z_cuda_absval1
    procedure, pass(x) :: absval2  => z_cuda_absval2

    final              :: z_cuda_vect_finalize
  end type psb_z_vect_cuda

  public  :: psb_z_vect_cuda_
  private :: constructor
  interface psb_z_vect_cuda_
    module procedure constructor
  end interface psb_z_vect_cuda_

contains
  function constructor(x) result(this)
    complex(psb_dpk_)        :: x(:)
    type(psb_z_vect_cuda) :: this

    integer(psb_ipk_) :: info

    this%v = x
    call this%asb(size(x), info)
  end function constructor
    
  subroutine z_cuda_device_wait()
    call psb_cudaSync()
  end subroutine z_cuda_device_wait

  subroutine z_cuda_new_buffer(n, x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    if(psb_cuda_DeviceHasUVA()) then       
      if(allocated(x%combuf)) then 
        if(size(x%combuf) < n) then 
          if(x%combuf_reg) call inner_unregister(x%combuf)
          x%combuf_reg = .false.
          x%dt_c_buf   = c_null_ptr
          deallocate(x%combuf, stat = info)
        end if
      end if
      ! Registered lazily (combuf_pin) at the first exchange through the
      ! host buffer: not needed when the exchange runs on device buffers
      if(.not. allocated(x%combuf)) call psb_realloc(n, x%combuf, info)
    else
      call psb_realloc(n, x%combuf, info)
    end if

    ! DT_BUF (device staging of COMBUF) is allocated lazily by
    ! z_cuda_dtbuf_need, only on the paths that use it: not needed with
    ! UVA (pinned COMBUF) nor with the shared device buffer (CUDA-aware MPI)

    if(c_associated(x%i_buf)) then 
      if(x%i_buf_sz < n) then
        call freeInt(x%i_buf)
        x%i_buf = c_null_ptr
        x%i_buf_sz = 0
      end if
    end if

    if(.not.c_associated(x%i_buf)) then
      info = allocateInt(x%i_buf, n)
      x%i_buf_sz = n
    end if

    call z_cuda_comm_buf_acquire(x, n)
  end subroutine z_cuda_new_buffer

  !
  ! Register (pin) COMBUF for the UVA host-buffer exchange, once per
  ! allocation of COMBUF; DT_C_BUF is its device alias.
  !
  subroutine z_cuda_combuf_pin(x, info)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer, intent(out)                  :: info

    info = psb_success_
    if(x%combuf_reg) return
    if(.not. allocated(x%combuf)) then
      info = -1
      return
    end if
    info = inner_register(x%combuf, x%dt_c_buf)
    x%combuf_reg = (info == psb_success_)
    if(info /= psb_success_) write(0, *) 'Error from inner_register (combuf) ', info
  end subroutine z_cuda_combuf_pin

  !
  ! DT_BUF large enough to stage the whole COMBUF (offsets as in COMBUF);
  ! the previous exchange is complete (device_wait), so it can be replaced.
  !
  subroutine z_cuda_dtbuf_need(x, info)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer, intent(out)                  :: info

    integer :: n
    info = psb_success_
    n = 0
    if(allocated(x%combuf)) n = size(x%combuf)
    if(c_associated(x%dt_buf) .and. (x%dt_buf_sz >= n)) return
    if(c_associated(x%dt_buf)) call freeDoubleComplex(x%dt_buf)
    x%dt_buf    = c_null_ptr
    x%dt_buf_sz = 0
    info = allocateDoubleComplex(x%dt_buf,max(n, 1))
    if(info == psb_success_) x%dt_buf_sz = max(n, 1)
  end subroutine z_cuda_dtbuf_need

  subroutine z_cuda_maybe_free_buffer(x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    call z_cuda_comm_buf_release(x)
    if(psb_cuda_get_maybe_free_buffer()) call x%free_buffer(info)
  end subroutine z_cuda_maybe_free_buffer

  subroutine z_cuda_free_buffer(x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    call z_cuda_comm_buf_release(x)
    if(allocated(x%pinned_buffer)) then 
      call inner_unregister(x%pinned_buffer)
      deallocate(x%pinned_buffer, stat = info)
    end if

    if(allocated(x%combuf)) then 
      if(x%combuf_reg) call inner_unregister(x%combuf)
      deallocate(x%combuf, stat = info)
    end if

    x%combuf_reg = .false.
    x%dt_c_buf   = c_null_ptr
    if(allocated(x%buffer)) then 
      deallocate(x%buffer, stat = info)
    end if

    if(c_associated(x%dt_buf)) then 
      call freeDoubleComplex(x%dt_buf)
      x%dt_buf  = c_null_ptr
    end if

    if(c_associated(x%i_buf)) then 
      call freeInt(x%i_buf)
      x%i_buf = c_null_ptr
    end if

    x%dt_buf_sz = 0
    x%i_buf_sz = 0
  end subroutine z_cuda_free_buffer

  subroutine z_cuda_check_addr(x)
    class(psb_z_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) info;
    select type(ii => x) 
      class is (psb_z_vect_cuda) 
        info = checkMultiVecDeviceDoubleComplex(x%deviceVect)
      class default
        write(0, *) 'Check addr: cuda version, why am I here? '
    end select
  end subroutine z_cuda_check_addr

  subroutine z_cuda_gthzv_x(i, n, idx, x, y)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_z_vect_cuda)      :: x
    complex(psb_dpk_)              :: y(:)
    
    integer :: info, ni

    info = psb_success_

    select type(ii => idx) 
      class is (psb_i_vect_cuda) 
        if(ii%is_host()) call ii%sync()
        if(x%is_host())  call x%sync()

        if(psb_cuda_DeviceHasUVA()) then 
          !
          ! Only need a sync in this branch; in the others
          ! cudamemCpy acts as a sync point.
          !
          if(allocated(x%pinned_buffer)) then  
            if(size(x%pinned_buffer) < n) then 
              call inner_unregister(x%pinned_buffer)
              deallocate(x%pinned_buffer, stat = info)
            end if
          end if

          if(.not. allocated(x%pinned_buffer)) then
            allocate(x%pinned_buffer(n), stat = info)
            if(info == psb_success_) info = inner_register(x%pinned_buffer, x%dt_p_buf)        
            if(info /= psb_success_) write(0, *) 'Error from inner_register ', info
          endif

          info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, 0, n, i, &
                                          & ii%deviceVect, 1, x%dt_p_buf, 1)
          call psb_cudaSync()
          y(1 : n) = x%pinned_buffer(1 : n)
        else
          if(allocated(x%buffer)) then 
            if(size(x%buffer) < n) then 
              deallocate(x%buffer, stat = info)
            end if
          end if

          if(.not. allocated(x%buffer)) then
            allocate(x%buffer(n), stat = info)
          end if

          if(x%dt_buf_sz < n) then 
            if(c_associated(x%dt_buf)) then 
              call freeDoubleComplex(x%dt_buf)
              x%dt_buf = c_null_ptr
            end if
            info = allocateDoubleComplex(x%dt_buf, n)
            x%dt_buf_sz = n
          end if
          if(info == psb_success_) info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, &
                                                  & 0, n, i, ii%deviceVect, 1, x%dt_buf, 1)
          if(info == psb_success_) info = readDoubleComplex(x%dt_buf, y, n)
        endif

      class default
        ! Do not go for brute force, but move the index vector
        ni = size(ii%v)

        if(x%i_buf_sz < ni) then 
          if(c_associated(x%i_buf)) then 
            call freeInt(x%i_buf)
            x%i_buf = c_null_ptr
          end if
          info = allocateInt(x%i_buf, ni)
          x%i_buf_sz = ni
        end if

        if(allocated(x%buffer)) then 
          if(size(x%buffer) < n) then 
            deallocate(x%buffer, stat = info)
          end if
        end if

        if(.not. allocated(x%buffer)) then
          allocate(x%buffer(n), stat = info)
        end if

        if(x%dt_buf_sz < n) then 
          if(c_associated(x%dt_buf)) then 
            call freeDoubleComplex(x%dt_buf)
            x%dt_buf = c_null_ptr
          end if
          info = allocateDoubleComplex(x%dt_buf, n)
          x%dt_buf_sz = n
        end if

        if(info == psb_success_) info = writeInt(x%i_buf, ii%v, ni)
        if(info == psb_success_) info = igathMultiVecDeviceDoubleComplex(x%deviceVect, &
                                            & 0, n, i, x%i_buf, 1, x%dt_buf, 1)
        if(info == psb_success_) info = readDoubleComplex(x%dt_buf, y, n)
    end select
  end subroutine z_cuda_gthzv_x

  subroutine z_cuda_gthzbuf(i, n, idx, x)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_z_vect_cuda)      :: x

    integer ::  info, ni
    info = psb_success_
    !!$  write(0, *) 'Starting gth_zbuf'
    if(.not. allocated(x%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'gthzbuf')
      return
    end if

    select type(ii => idx) 
      class is (psb_i_vect_cuda) 
        if(ii%is_host()) call ii%sync()
        if(x%is_host())  call x%sync()

        if(x%dev_comm()) then
          ! CUDA-aware MPI: gather into the device buffer, MPI reads it there
          info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, 0, n, i, &
                                                & ii%deviceVect, i, x%dc_buf, 1)
        else if(psb_cuda_DeviceHasUVA()) then 
          call z_cuda_combuf_pin(x,info)
          if(info == psb_success_) info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, 0, n, i, &
                                                                        & ii%deviceVect, i, x%dt_c_buf, 1)
        else
          call z_cuda_dtbuf_need(x,info)
          if(info == psb_success_) info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, 0, n, i, &
                                                                        & ii%deviceVect, i, x%dt_buf, 1)
          if(info == psb_success_) info = readDoubleComplex(i, x%dt_buf, x%combuf(i:), n, 1)
        endif

      class default
        ! Do not go for brute force, but move the index vector
        ni = size(ii%v)
        info = psb_success_
        if(.not. c_associated(x%i_buf)) then 
          info = allocateInt(x%i_buf, ni)
          x%i_buf_sz = ni
        end if

        if(info == psb_success_) info = writeInt(i, x%i_buf, ii%v(i:), n, 1)
        if(info == psb_success_) then
          if(x%dev_comm()) then
            info = igathMultiVecDeviceDoubleComplex(x%deviceVect, 0, n, i, &
                                            & x%i_buf, i,x%dc_buf, 1)
          else
            call z_cuda_dtbuf_need(x, info)
            if(info == psb_success_) info = igathMultiVecDeviceDoubleComplex(x%deviceVect, 0, n, i, &
                                                                    & x%i_buf, i, x%dt_buf, 1)
            if(info == psb_success_) info = readDoubleComplex(i, x%dt_buf, x%combuf(i:), n, 1)
          end if
        end if
    end select
  end subroutine z_cuda_gthzbuf

  !
  !> \brief Take the device buffer of the process for the halo exchange
  !!        prepared by new_buffer. It is taken only with CUDA-aware MPI and
  !!        when no other vector is using it, otherwise the exchange goes
  !!        through the host COMBUF. The buffer has the same layout as COMBUF
  !!        and is released by maybe_free_buffer.
  !! \param x  vector of the exchange
  !! \param n  number of entries sent and received by the exchange
  !
  subroutine z_cuda_comm_buf_acquire(x, n)
    use psb_cuda_env_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: n

    call z_cuda_comm_buf_release(x)
    if(.not. psb_cuda_get_dev_comm()) return
    x%dc_on = psb_cuda_comm_buf_acquire(int(max(n,1), c_size_t) * int((2*psb_sizeof_dp), c_size_t), x%dc_buf)
  end subroutine z_cuda_comm_buf_acquire

  !
  !> \brief Give back the device buffer of the process, if this vector has it.
  !! \param x  vector of the exchange
  !
  subroutine z_cuda_comm_buf_release(x)
    use psb_cuda_env_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x

    if(x%dc_on) call psb_cuda_comm_buf_release()
    x%dc_on  = .false.
    x%dc_buf = c_null_ptr
  end subroutine z_cuda_comm_buf_release

  subroutine z_cuda_dev_comm_reserve(x, n, buffer_is_new)
    use psb_cuda_env_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: n
    integer(psb_ipk_), intent(out)        :: buffer_is_new

    ! Same size requested later by the exchange itself (new_buffer)
    call psb_cuda_comm_buf_reserve(int(max(n,1), c_size_t) * int((2*psb_sizeof_dp), c_size_t), buffer_is_new)
  end subroutine z_cuda_dev_comm_reserve

  function z_cuda_dev_comm(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in) :: x
    logical :: res
    res = x%dc_on
  end function z_cuda_dev_comm

  ! Device buffer while held (new_buffer/maybe_free_buffer), else host COMBUF
  function z_cuda_comm_buf_ptr(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in), target :: x
    type(c_ptr) :: res

    if(x%dc_on) then
      res = x%dc_buf
    else
      res = c_null_ptr
      if(allocated(x%combuf)) then
        if(size(x%combuf) > 0) res = c_loc(x%combuf)
      end if
    end if
  end function z_cuda_comm_buf_ptr

  subroutine z_cuda_comm_buf_copy(x, dst, src, n)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: dst, src, n

    integer(psb_ipk_) :: info
    if(n <= 0) return
    if(x%dev_comm()) then
      info = copyDeviceRange(x%dc_buf, dst, src, n, int((2*psb_sizeof_dp), c_int))
      if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, &
                                                & 'z_cuda_comm_buf_copy')
    else
      x%combuf(dst : dst+n-1) = x%combuf(src : src+n-1)
    end if
  end subroutine z_cuda_comm_buf_copy

  subroutine z_cuda_sctb(n, idx, x, beta, y)
    implicit none
    !use psb_const_mod
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    complex(psb_dpk_)          :: x(:), beta
    class(psb_z_vect_cuda)  :: y

    integer(psb_ipk_)     :: info

    if(n == 0) return

    if(y%is_dev()) call y%sync()

    call y%psb_z_base_vect_type%sctb(n, idx, x, beta)
    call y%set_host()
  end subroutine z_cuda_sctb

  subroutine z_cuda_sctb_x(i, n, idx, x, beta, y)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_)              :: x(:), beta
    class(psb_z_vect_cuda)      :: y

    integer :: info, ni

    select type(ii => idx) 
      class is (psb_i_vect_cuda) 
        if(ii%is_host()) call ii%sync()
        if(y%is_host())  call y%sync()
        
        if(psb_cuda_DeviceHasUVA()) then 
          if(allocated(y%pinned_buffer)) then  
            if(size(y%pinned_buffer) < n) then 
              call inner_unregister(y%pinned_buffer)
              deallocate(y%pinned_buffer, stat = info)
            end if
          end if

          if(.not. allocated(y%pinned_buffer)) then
            allocate(y%pinned_buffer(n), stat = info)
            if(info == psb_success_) info = inner_register(y%pinned_buffer, y%dt_p_buf)        
            if(info /= psb_success_) write(0, *) 'Error from inner_register ', info
          endif

          y%pinned_buffer(1:n) = x(1:n) 
          info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, 0, n, i, &
                                  & ii%deviceVect, 1, y%dt_p_buf, 1, beta)
        else
          if(allocated(y%buffer)) then 
            if(size(y%buffer) < n) then 
              deallocate(y%buffer, stat = info)
            end if
          end if
          
          if(.not. allocated(y%buffer)) then
            allocate(y%buffer(n), stat = info)
          end if

          if(y%dt_buf_sz < n) then 
            if(c_associated(y%dt_buf)) then 
              call freeDoubleComplex(y%dt_buf)
              y%dt_buf = c_null_ptr
            end if
            info = allocateDoubleComplex(y%dt_buf, n)
            y%dt_buf_sz = n
          end if
          info = writeDoubleComplex(y%dt_buf, x, n)
          info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, 0, n, i, &
                                    & ii%deviceVect, 1, y%dt_buf, 1, beta)
        end if
        
      class default
        ni = size(ii%v)
        
        if(y%i_buf_sz < ni) then 
          if(c_associated(y%i_buf)) then 
            call freeInt(y%i_buf)
            y%i_buf = c_null_ptr
          end if
          info = allocateInt(y%i_buf, ni)
          y%i_buf_sz = ni
        end if

        if(allocated(y%buffer)) then 
          if(size(y%buffer) < n) then 
            deallocate(y%buffer, stat = info)
          end if
        end if

        if(.not. allocated(y%buffer)) then
          allocate(y%buffer(n), stat = info)
        end if

        if(y%dt_buf_sz < n) then 
          if(c_associated(y%dt_buf)) then 
            call freeDoubleComplex(y%dt_buf)
            y%dt_buf = c_null_ptr
          end if
          info = allocateDoubleComplex(y%dt_buf, n)
          y%dt_buf_sz = n
        end if

        if(info == psb_success_) info = writeInt(y%i_buf, ii%v(i:i+n-1), n)
        info = writeDoubleComplex(y%dt_buf, x, n)
        info = iscatMultiVecDeviceDoubleComplex(y%deviceVect, 0, n, 1, &
                                  & y%i_buf, 1, y%dt_buf, 1, beta)
    end select

    !
    !  Need a sync here to make sure we are not reallocating
    !  the buffers before iscatMulti has finished.
    !
    call psb_cudaSync()       
    call y%set_dev()
  end subroutine z_cuda_sctb_x

  subroutine z_cuda_sctb_buf(i, n, idx, beta, y)
    use psi_serial_mod
    use psb_cuda_env_mod
    implicit none
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_)              :: beta
    class(psb_z_vect_cuda)      :: y

    integer(psb_ipk_) :: info, ni
    
    !!$  write(0, *) 'Starting sctb_buf'
    if(.not. allocated(y%combuf)) then 
      call psb_errpush(psb_err_alloc_dealloc_, 'sctb_buf')
      return
    end if
    
    select type(ii => idx) 
      class is (psb_i_vect_cuda)   
        if(ii%is_host()) call ii%sync()
        if(y%is_host())  call y%sync()
        if(y%dev_comm()) then
          ! CUDA-aware MPI: received data are already in the device buffer
          info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, 0, n, i, &
                                  & ii%deviceVect, i, y%dc_buf, 1, beta)
        else if(psb_cuda_DeviceHasUVA()) then 
          call z_cuda_combuf_pin(y, info)
          if(info == psb_success_) info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, 0, n, i, &
                                                          & ii%deviceVect, i, y%dt_c_buf, 1, beta)
        else 
          call z_cuda_dtbuf_need(y,info)
          if(info == psb_success_) info = writeDoubleComplex(i, y%dt_buf, y%combuf(i:), n, 1)
          if(info == psb_success_) info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, 0, n, i, &
                                                          & ii%deviceVect, i, y%dt_buf, 1, beta)
        end if

      class default
        !call y%sct(n, ii%v(i:), x, beta)
        ni = size(ii%v)
        info = psb_success_
        if(.not.c_associated(y%i_buf)) then 
          info = allocateInt(y%i_buf, ni)
          y%i_buf_sz = ni
        end if
        if(info == psb_success_) info = writeInt(i, y%i_buf, ii%v(i:), n, 1)
        if(info == psb_success_) then
          if(y%dev_comm()) then
            info = iscatMultiVecDeviceDoubleComplex(y%deviceVect, 0, n, i, &
                                    & y%i_buf, i, y%dc_buf, 1, beta)
          else
            call z_cuda_dtbuf_need(y,info)
            if(info == psb_success_) info = writeDoubleComplex(i, y%dt_buf, y%combuf(i:), n, 1)
            if(info == psb_success_) info = iscatMultiVecDeviceDoubleComplex(y%deviceVect, &
                                            & 0, n, i, y%i_buf, i, y%dt_buf, 1, beta)
          end if
        end if
    end select
    ! The scatter wrote on the device: the device copy is now the valid one
    ! (without this a vector that was in sync state kept a stale host copy)
    call y%set_dev()
    !!$  write(0, *) 'Done sctb_buf'
  end subroutine z_cuda_sctb_buf

  subroutine z_cuda_bld_x(x, this, scratch)
    use psb_base_mod
    class(psb_z_vect_cuda), intent(inout) :: x
    complex(psb_dpk_), intent(in)            :: this(:)
    logical, intent(in), optional :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    call psb_realloc(size(this), x%v, info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'z_cuda_bld_x', i_err = (/size(this), izero, izero, izero, izero/))
    end if

    x%v(:) = this(:) 
    call x%set_host()
    call x%sync()
  end subroutine z_cuda_bld_x

  !
  ! Build a vector of N entries directly on the device. The device array is
  ! allocated and zeroed there, the host copy is allocated but not touched (no
  ! page is faulted in, nothing is copied) and is filled by sync only when the
  ! host needs it. The result is zero with or without SCRATCH.
  !
  subroutine z_cuda_bld_mn(x, n, scratch)
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_mpk_), intent(in)         :: n
    logical, intent(in), optional :: scratch

    integer(psb_ipk_) :: info

    info = psb_success_
    if(c_associated(x%deviceVect)) then
      if(getMultiVecDeviceSize(x%deviceVect) /= n) then
        call freeMultiVecDevice(x%deviceVect)
        x%deviceVect = c_null_ptr
      end if
    end if
    if(.not. c_associated(x%deviceVect)) then
      info = FallocMultiVecDevice(x%deviceVect, 1, n, spgpu_type_complex_double)
      if(info == spgpu_outofmem) info = psb_err_alloc_request_
    end if
    if(info == psb_success_) then
      if(allocated(x%v)) then
        if(size(x%v) /= n) deallocate(x%v, stat = info)
      end if
      if(.not. allocated(x%v)) allocate(x%v(n), stat = info)
    end if
    if((info == psb_success_) .and. (n > 0)) info = setScalDevice(zzero, 1, n, 1, x%deviceVect)
    if(info == psb_success_) then
      call x%set_dev()
      ! Halo exchange can resize this vector later, which requires an assembled vector.
      call x%set_asb()
    else
      call psb_errpush(psb_err_alloc_request_, 'z_cuda_bld_mn', i_err = (/n, n, n, n, n/))
    end if
  end subroutine z_cuda_bld_mn

  subroutine z_cuda_set_host(x)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    
    x%state = is_host
  end subroutine z_cuda_set_host

  subroutine z_cuda_set_dev(x)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    
    x%state = is_dev
  end subroutine z_cuda_set_dev

  subroutine z_cuda_set_sync(x)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    
    x%state = is_sync
  end subroutine z_cuda_set_sync

  function z_cuda_is_dev(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in) :: x
    logical :: res
  
    res = (x%state == is_dev)
  end function z_cuda_is_dev
  
  function z_cuda_is_host(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_host)
  end function z_cuda_is_host

  function z_cuda_is_sync(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_sync)
  end function z_cuda_is_sync

  function z_cuda_get_nrows(x) result(res)
    implicit none
    class(psb_z_vect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = izero
    if(allocated(x%v)) res = size(x%v)
  end function z_cuda_get_nrows

  function z_cuda_get_fmt() result(res)
    implicit none
    character(len=5)  :: res
    res = 'zGPU'
  end function z_cuda_get_fmt
  
  subroutine z_cuda_all(n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)       :: n
    class(psb_z_vect_cuda), intent(out) :: x
    integer(psb_ipk_), intent(out)      :: info
    
    call psb_realloc(n, x%v, info)
    if(info == psb_success_) call x%set_host()
    if(info == psb_success_) call x%sync_space(info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'z_cuda_all', i_err = (/n, n, n, n, n/))
    end if
  end subroutine z_cuda_all

  subroutine z_cuda_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    ! Since we are overwriting, make sure to do it on the GPU side
    call x%set_dev()
    call x%set_scal(zzero)
  end subroutine z_cuda_zero

  subroutine z_cuda_asb_m(n, x, info, scratch)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_mpk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    logical, intent(in), optional :: scratch

    logical :: scratch_
    integer(psb_mpk_) :: nd

    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    if(x%is_dev()) then 
      nd = getMultiVecDeviceSize(x%deviceVect)
      if(nd < n) then 
        call x%sync()
        call x%psb_z_base_vect_type%asb(n, info, scratch = scratch_)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()
      end if
    else
      if(x%get_nrows() < n) then 
        call x%psb_z_base_vect_type%asb(n, info, scratch = scratch_)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()      
      end if
    end if
  end subroutine z_cuda_asb_m

  subroutine z_cuda_sync_space(x, info)
    use psb_base_mod, only : psb_realloc
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info 

    integer(psb_ipk_) :: nh, nd
    
    info = psb_success_ 
    if(.not. allocated(x%v)) then 
      nh = 0
    else
      nh = size(x%v)
    end if

    if(x%is_dev()) then
      nd = getMultiVecDeviceSize(x%deviceVect)
      if(nh < nd ) call psb_realloc(nd, x%v, info)
    else
      if(c_associated(x%deviceVect)) then 
        nd = getMultiVecDeviceSize(x%deviceVect)
        if(nd < nh ) then 
          call freeMultiVecDevice(x%deviceVect)
          x%deviceVect = c_null_ptr
        end if
      end if

      if(.not. c_associated(x%deviceVect)) then 
        info = FallocMultiVecDevice(x%deviceVect, 1, nh, spgpu_type_complex_double)
        if(info == spgpu_outofmem) info = psb_err_alloc_request_
      end if
    end if
  end subroutine z_cuda_sync_space

  subroutine z_cuda_sync(x)
    use psb_base_mod, only : psb_realloc
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) :: n, info   
    info = psb_success_

    if(x%is_host()) then 
      if(.not. c_associated(x%deviceVect)) then 
        n    = size(x%v)
        info = FallocMultiVecDevice(x%deviceVect, 1, n, spgpu_type_complex_double)
      end if
      if(info == psb_success_) info = writeMultiVecDevice(x%deviceVect, x%v)
    else if(x%is_dev()) then 
      n    = getMultiVecDeviceSize(x%deviceVect)
      if(.not. allocated(x%v)) then 
        !!$ write(0, *) 'Incoherent situation : x%v not allocated'
        call psb_realloc(n, x%v, info)
      end if

      if((n > size(x%v)) .or. (n > x%get_nrows())) then 
        !!$ write(0, *) 'Incoherent situation : sizes', n, size(x%v), x%get_nrows()
        call psb_realloc(n, x%v, info)
      end if
      info = readMultiVecDevice(x%deviceVect, x%v)
    end if

    if(info == psb_success_) call x%set_sync()
    if(info /= psb_success_) then
      info = psb_err_internal_error_
      call psb_errpush(info, 'z_cuda_sync')
    end if
  end subroutine z_cuda_sync

  subroutine z_cuda_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    
    info = psb_success_
    if(allocated(x%v)) deallocate(x%v, stat = info)
    if(c_associated(x%deviceVect)) then
      !!$ write(0, *)'z_cuda_free Calling freeMultiVecDevice'
      call freeMultiVecDevice(x%deviceVect)
      x%deviceVect=c_null_ptr
    end if
    call x%free_buffer(info)
    call x%set_sync()
  end subroutine z_cuda_free

  subroutine z_cuda_set_scal(x, val, first, last)
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x
    complex(psb_dpk_), intent(in)            :: val
    integer(psb_ipk_), optional :: first, last
    
    integer(psb_ipk_) :: info, first_, last_
    first_ = 1
    last_  = x%get_nrows()
    if(present(first)) first_ = max(1, first)
    if(present(last))  last_  = min(last, last_)
    
    info = setScalDevice(val, first_, last_, 1, x%deviceVect)
    call x%set_dev()
  end subroutine z_cuda_set_scal

  function z_cuda_dot_v(n, x, y) result(res)
    implicit none
    integer(psb_ipk_), intent(in)              :: n
    class(psb_z_vect_cuda), intent(inout)      :: x
    class(psb_z_base_vect_type), intent(inout) :: y
    complex(psb_dpk_)  :: res

    integer(psb_ipk_) :: info

    res = zzero
    !
    ! Note: this is the gpu implementation.
    !  When we get here, we are sure that X is of
    !  TYPE psb_z_vect
    !
    select type(yy => y)
      type is (psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(yy%is_host()) call yy%sync()
        info = dotMultiVecDevice(res, n, x%deviceVect, yy%deviceVect)
        if(info /= psb_success_) then 
          info = psb_err_internal_error_
          call psb_errpush(info, 'z_cuda_dot_v')
        end if

      class default
        ! y%sync is done in dot_a
        if(x%is_dev()) call x%sync()
        res = y%dot(n, x%v)
    end select
  end function z_cuda_dot_v

  !
  ! Fused local dot products y1.x, y2.x [, y3.x] in one kernel and one
  ! device->host transfer (same meaning as the base dot3v: the y's are
  ! conjugated in the complex case). Falls back to the base implementation
  ! when an operand is not a CUDA vector.
  !
  subroutine z_cuda_dot3v(n, x, y1, y2, res, y3)
    implicit none
    integer(psb_ipk_), intent(in)              :: n
    class(psb_z_vect_cuda), intent(inout)      :: x
    class(psb_z_base_vect_type), intent(inout) :: y1, y2
    complex(psb_dpk_), intent(out)                :: res(:)
    class(psb_z_base_vect_type), intent(inout), optional :: y3

    complex(c_double_complex)  :: r3(3)
    integer(psb_ipk_) :: info
    logical           :: on_dev

    on_dev = .false.
    select type(yy1 => y1)
      type is(psb_z_vect_cuda)
        select type(yy2 => y2)
          type is(psb_z_vect_cuda)
            if(present(y3)) then
              select type(yy3 => y3)
                type is (psb_z_vect_cuda)
                  on_dev = .true.
                  if(x%is_host())   call x%sync()
                  if(yy1%is_host()) call yy1%sync()
                  if(yy2%is_host()) call yy2%sync()
                  if(yy3%is_host()) call yy3%sync()
                  info = dot3MultiVecDevice(r3, n, x%deviceVect, yy1%deviceVect, &
                                                  & yy2%deviceVect, yy3%deviceVect)
              end select
            else
              on_dev = .true.
              if(x%is_host())   call x%sync()
              if(yy1%is_host()) call yy1%sync()
              if(yy2%is_host()) call yy2%sync()
              info = dot3MultiVecDevice(r3, n, x%deviceVect, yy1%deviceVect,&
                                              & yy2%deviceVect, c_null_ptr)
            end if
        end select
    end select

    if(on_dev) then
      if(info /= psb_success_) then
        info = psb_err_internal_error_
        call psb_errpush(info, 'z_cuda_dot3v')
      end if
      res(1) = r3(1)
      res(2) = r3(2)
      if(present(y3)) res(3) = r3(3)
    else
      res(1) = y1%dot(n,x)
      res(2) = y2%dot(n,x)
      if(present(y3)) res(3) = y3%dot(n,x)
    end if
  end subroutine z_cuda_dot3v

  function z_cuda_dot_a(n, x, y) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    complex(psb_dpk_), intent(in)            :: y(:)
    complex(psb_dpk_)  :: res

    complex(psb_dpk_), external  :: zdotc
    
    if(x%is_dev()) call x%sync()
    res = zdotc(n, y, 1, x%v, 1)
  end function z_cuda_dot_a
    
  subroutine z_cuda_axpby_v(m, alpha, x, beta, y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent (in)                 :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x
    class(psb_z_vect_cuda), intent(inout)       :: y
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: nx, ny
    info = psb_success_

    select type(xx => x)
      type is (psb_z_vect_cuda)
        ! Do something different here 
        if((beta /= zzero) .and. y%is_host()) call y%sync()
        if(xx%is_host()) call xx%sync()

        nx = getMultiVecDeviceSize(xx%deviceVect)
        ny = getMultiVecDeviceSize(y%deviceVect)
        if((nx < m) .or. (ny < m)) then
          info = psb_err_internal_error_
        else
          info = axpbyMultiVecDevice(m, alpha, xx%deviceVect, beta, y%deviceVect)
        end if
        call y%set_dev()

      class default
        ! Do it on the host side
        if((alpha /= zzero) .and. (x%is_dev())) call x%sync()
        call y%axpby(m, alpha, x%v, beta, info)
    end select
  end subroutine z_cuda_axpby_v

  subroutine z_cuda_upd_xyz(m, alpha, beta, gamma, delta, x, y, z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent (in)                 :: alpha, beta, gamma, delta
    class(psb_z_base_vect_type), intent(inout)  :: x, y
    class(psb_z_vect_cuda), intent(inout)       :: z
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: nx, ny, nz
    logical           :: gpu_done
    info = psb_success_
    gpu_done = .false.

    select type(xx => x)
      class is (psb_z_vect_cuda)
        select type(yy => y)
          class is (psb_z_vect_cuda)
            select type(zz => z)
              class is (psb_z_vect_cuda)
                ! Do something different here 
                if((beta /= zzero) .and. yy%is_host()) call yy%sync()
                if((delta /= zzero) .and. zz%is_host()) call zz%sync()
                if(xx%is_host()) call xx%sync()

                nx = getMultiVecDeviceSize(xx%deviceVect)
                ny = getMultiVecDeviceSize(yy%deviceVect)
                nz = getMultiVecDeviceSize(zz%deviceVect)

                if((nx < m) .or. (ny < m) .or. (nz < m)) then
                  info = psb_err_internal_error_
                else
                  info = upd_xyzMultiVecDevice(m, alpha, beta, gamma, delta, &
                                  & xx%deviceVect, yy%deviceVect, zz%deviceVect)
                end if
                call yy%set_dev()
                call zz%set_dev()
                gpu_done = .true.
            end select
        end select
    end select
      
    if(.not. gpu_done) then 
      if(x%is_host()) call x%sync()
      if(y%is_host()) call y%sync()
      if(z%is_host()) call z%sync()
      call y%axpby(m, alpha, x, beta, info)
      call z%axpby(m, gamma, y, delta, info)
    end if
  end subroutine z_cuda_upd_xyz

  subroutine z_cuda_xyzw(m, a, b, c, d, e, f, x, y, z, w, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent (in)                 :: a, b, c, d, e, f
    class(psb_z_base_vect_type), intent(inout)  :: x, y, z
    class(psb_z_vect_cuda), intent(inout)       :: w
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: nx, ny, nz, nw
    logical :: gpu_done

    info = psb_success_
    gpu_done = .false.
    if((a == zzero) .or. (b == zzero) .or.  (c==zzero) &
        &.or. (d==zzero)  .or. (e==zzero).or.(f==zzero)) then
      write(0, *) 'XYZW assumes  a, b, c, d, e, f are all nonzero'
    else
      select type(xx => x)
        class is (psb_z_vect_cuda)
          select type(yy => y)
            class is (psb_z_vect_cuda)
              select type(zz => z)
                class is (psb_z_vect_cuda)
                  ! Do something different here 
                  if(xx%is_host()) call xx%sync()
                  if(yy%is_host()) call yy%sync()
                  if(zz%is_host()) call zz%sync()
                  if(w%is_host())  call w%sync()
                  nx = getMultiVecDeviceSize(xx%deviceVect)
                  ny = getMultiVecDeviceSize(yy%deviceVect)
                  nz = getMultiVecDeviceSize(zz%deviceVect)
                  nw = getMultiVecDeviceSize(w%deviceVect)
                  if((nx < m) .or. (ny < m) .or. (nz < m) .or. (nw < m)) then
                    info = psb_err_internal_error_
                  else
                    info = xyzwMultiVecDevice(m, a, b, c, d, e, f, &
                            & xx%deviceVect, yy%deviceVect, zz%deviceVect, w%deviceVect)
                  end if
                  call yy%set_dev()
                  call zz%set_dev()
                  call w%set_dev()
                  gpu_done = .true.
              end select
          end select
      end select
      
      if(.not. gpu_done) then 
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        if(z%is_host()) call z%sync()
        if(w%is_host()) call w%sync()
        call y%axpby(m, a, x, b, info)
        call z%axpby(m, c, y, d, info)
        call w%axpby(m, e, z, f, info)
      end if
    end if
  end subroutine z_cuda_xyzw
  
  subroutine z_cuda_axpby_a(m, alpha, x, beta, y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: m
    complex(psb_dpk_), intent (in)           :: alpha, beta
    complex(psb_dpk_), intent(in)            :: x(:)
    class(psb_z_vect_cuda), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info
    
    if((beta /= zzero) .and. (y%is_dev())) call y%sync()
    call psb_geaxpby(m, alpha, x, beta, y%v, info)
    call y%set_host()
  end subroutine z_cuda_axpby_a

  subroutine z_cuda_mlt_v(x, y, info)
    use psi_serial_mod
    implicit none
    class(psb_z_base_vect_type), intent(inout) :: x
    class(psb_z_vect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(out)             :: info

    integer(psb_ipk_) :: i, n
    
    info = psb_success_
    n = min(x%get_nrows(), y%get_nrows())

    select type(xx => x)
      type is (psb_z_base_vect_type)
        if(y%is_dev()) call y%sync()
        do i = 1, n
          y%v(i) = y%v(i) * xx%v(i)
        end do
        call y%set_host()

      type is (psb_z_vect_cuda)
        ! Do something different here 
        if(y%is_host())  call y%sync()
        if(xx%is_host()) call xx%sync()
        info = axyMultiVecDevice(n, zone, xx%deviceVect, y%deviceVect)
        call y%set_dev()

      class default
        if(xx%is_dev()) call xx%sync()
        if(y%is_dev())  call y%sync()
        call y%mlt(xx%v, info)
        call y%set_host()
    end select
  end subroutine z_cuda_mlt_v

  subroutine z_cuda_mlt_a(x, y, info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)            :: x(:)
    class(psb_z_vect_cuda), intent(inout) :: y
    integer(psb_ipk_), intent(out)        :: info
    integer(psb_ipk_) :: i, n
    
    info = psb_success_
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_vect_type%mlt(x, info)
    ! set_host() is invoked in the base method
  end subroutine z_cuda_mlt_a

  subroutine z_cuda_mlt_a_2(alpha, x, y, beta, z, info)
    use psi_serial_mod
    implicit none
    complex(psb_dpk_), intent(in)            :: alpha, beta
    complex(psb_dpk_), intent(in)            :: x(:), y(:)
    class(psb_z_vect_cuda), intent(inout) :: z
    integer(psb_ipk_), intent(out)        :: info

    integer(psb_ipk_) :: i, n
    
    info = psb_success_
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_vect_type%mlt(alpha, x, y, beta, info)
    ! set_host() is invoked in the base method
  end subroutine z_cuda_mlt_a_2

  subroutine z_cuda_mlt_v_2(alpha, x, y, beta, z, info, conjgx, conjgy)
    use psi_serial_mod
    use psb_string_mod
    implicit none
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x, y
    class(psb_z_vect_cuda), intent(inout)       :: z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional      :: conjgx, conjgy

    integer(psb_ipk_) :: i, n
    logical :: conjgx_, conjgy_

    if(.false.) then 
      ! These are present just for coherence with the
      ! complex versions; they do nothing here. 
      conjgx_ = .false.
      if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
      conjgy_ = .false.
      if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')
    end if
    
    n = min(x%get_nrows(), y%get_nrows(), z%get_nrows())

    !
    ! Need to reconsider BETA in the GPU side
    !  of things.
    !
    info = psb_success_
    select type(xx => x) 
      type is (psb_z_vect_cuda)
        select type (yy => y) 
          type is (psb_z_vect_cuda)
            if(xx%is_host()) call xx%sync()
            if(yy%is_host()) call yy%sync()
            if((beta /= zzero) .and. (z%is_host())) call z%sync()
            info = axybzMultiVecDevice(n, alpha, xx%deviceVect, &
                                    & yy%deviceVect, beta, z%deviceVect)
            call z%set_dev()

          class default
            if(xx%is_dev()) call xx%sync()
            if(yy%is_dev()) call yy%sync()
            if((beta /= zzero) .and. (z%is_dev())) call z%sync()
            call z%psb_z_base_vect_type%mlt(alpha, xx, yy, beta, info)
            call z%set_host()
        end select
        
      class default
        if(x%is_dev()) call x%sync()
        if(y%is_dev()) call y%sync()
        if((beta /= zzero) .and. (z%is_dev())) call z%sync()
        call z%psb_z_base_vect_type%mlt(alpha, x, y, beta, info)
        call z%set_host()
    end select
  end subroutine z_cuda_mlt_v_2

  subroutine z_cuda_scal(alpha, x)
    implicit none
    complex(psb_dpk_), intent (in)           :: alpha
    class(psb_z_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) :: info
    
    if(x%is_host()) call x%sync()
    info = scalMultiVecDevice(alpha, x%deviceVect)
    call x%set_dev()
  end subroutine z_cuda_scal

  function z_cuda_nrm2(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    real(psb_dpk_)  :: res

    integer(psb_ipk_) :: info
    ! WARNING: this should be changed.
    if(x%is_host()) call x%sync()
    info = nrm2MultiVecDeviceComplex(res, n, x%deviceVect)
  end function z_cuda_nrm2
  
  function z_cuda_amax(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    real(psb_dpk_)  :: res

    integer(psb_ipk_) :: info

    if(x%is_host()) call x%sync()
    info = amaxMultiVecDeviceComplex(res, n, x%deviceVect)
  end function z_cuda_amax

  function z_cuda_asum(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_z_vect_cuda), intent(inout) :: x
    real(psb_dpk_)  :: res

    integer(psb_ipk_) :: info

    if(x%is_host()) call x%sync()
    info = asumMultiVecDeviceComplex(res, n, x%deviceVect)
  end function z_cuda_asum

  subroutine z_cuda_absval1(x) 
    implicit none
    class(psb_z_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) :: n, info

    if(x%is_host()) call x%sync()
    n = x%get_nrows()
    info = absMultiVecDevice(n, zone, x%deviceVect)
  end subroutine z_cuda_absval1

  subroutine z_cuda_absval2(x, y) 
    implicit none
    class(psb_z_vect_cuda), intent(inout)       :: x
    class(psb_z_base_vect_type), intent(inout)  :: y

    integer(psb_ipk_) :: n, info

    n = min(x%get_nrows(), y%get_nrows())
    select type (yy=> y) 
      class is (psb_z_vect_cuda)
        if(x%is_host()) call x%sync()    
        if(yy%is_host()) call yy%sync()
        info = absMultiVecDevice(n, zone, x%deviceVect, yy%deviceVect)
      
      class default
        if(x%is_dev()) call x%sync()    
        if(y%is_dev()) call y%sync()
        call x%psb_z_base_vect_type%absval(y)
    end select
  end subroutine z_cuda_absval2

  subroutine z_cuda_vect_finalize(x)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    type(psb_z_vect_cuda), intent(inout)  :: x

    integer(psb_ipk_) :: info
    
    info = psb_success_
    call x%free(info)
  end subroutine z_cuda_vect_finalize

  subroutine z_cuda_ins_v(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: n, dupl, maxr
    class(psb_i_base_vect_type), intent(inout)  :: irl
    class(psb_z_base_vect_type), intent(inout)  :: val
    class(psb_z_vect_cuda), intent(inout)       :: x
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, isz
    logical :: done_cuda

    info = psb_success_
    if(psb_errstatus_fatal()) return 

    done_cuda = .false. 
    select type(virl => irl)
      class is (psb_i_vect_cuda) 
        select type(vval => val)
          class is (psb_z_vect_cuda) 
            if(vval%is_host()) call vval%sync()
            if(virl%is_host()) call virl%sync()
            if(x%is_host())    call x%sync()
            info = geinsMultiVecDeviceDoubleComplex(n, virl%deviceVect, &
                              & vval%deviceVect, dupl, 1, x%deviceVect)
            call x%set_dev()
            done_cuda = .true.
        end select
    end select

    if(.not. done_cuda) then 
      if(irl%is_dev()) call irl%sync()
      if(val%is_dev()) call val%sync()
      call x%ins(n, irl%v, val%v, dupl, maxr, info)
    end if

    if(info /= psb_success_) then 
      call psb_errpush(info, 'cuda_vect_ins')
      return
    end if
  end subroutine z_cuda_ins_v
  
  subroutine z_cuda_ins_a(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: n, dupl, maxr
    integer(psb_ipk_), intent(in)         :: irl(:)
    complex(psb_dpk_), intent(in)            :: val(:)
    class(psb_z_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(x%is_dev()) call x%sync()
    call x%psb_z_base_vect_type%ins(n, irl, val, dupl, maxr, info)
    call x%set_host()
  end subroutine z_cuda_ins_a
end module psb_z_cuda_vect_mod

!
! Multivectors
! 
module psb_z_cuda_multivect_mod
  use iso_c_binding
  use psb_const_mod
  use psb_error_mod
  use psb_z_multivect_mod
  use psb_z_base_multivect_mod
  use psb_cuda_env_mod
  use psb_i_multivect_mod
  use psb_i_cuda_multivect_mod
  use psb_i_vect_mod
  use psb_i_cuda_vect_mod
  use psb_i_vectordev_mod
  use psb_z_vectordev_mod
  use psb_base_vectordev_mod, only : qrMultiVecDevice, trsmMultiVecDevice
  use psb_i_base_vect_mod, only : psb_i_base_vect_type

  integer(psb_ipk_), parameter, private :: is_host = -1
  integer(psb_ipk_), parameter, private :: is_sync = 0 
  integer(psb_ipk_), parameter, private :: is_dev  = 1 

  
  type, extends(psb_z_base_multivect_type) :: psb_z_multivect_cuda
    integer(psb_ipk_)           :: state = is_host, m_nrows = 0, m_ncols = 0
    type(c_ptr)                 :: deviceVect = c_null_ptr
    complex(c_double_complex), allocatable :: buffer(:, :)
    type(c_ptr)                 :: dt_buf = c_null_ptr
    ! Halo exchange buffers: device copy of COMBUF (no UVA), mapped pointer to
    ! the registered COMBUF (UVA) and device copy of the index list.
    integer                     :: dt_buf_sz = 0
    type(c_ptr)                 :: dt_p_buf = c_null_ptr
    type(c_ptr)                 :: i_buf = c_null_ptr
    integer                     :: i_buf_sz = 0
    ! QR holds the shared device buffer across the move and halo exchanges.
    type(c_ptr), private :: dc_buf = c_null_ptr
    logical, private :: dc_on = .false., dc_held = .false.
  contains
    !
    !  Constructors/allocators
    !
    procedure, pass(x) :: bld_x => z_cuda_multi_bld_x
    procedure, pass(x) :: bld_n => z_cuda_multi_bld_n
    procedure, pass(x) :: all   => z_cuda_multi_all

    !
    ! Insert/set, assembly and free.
    !
    procedure, pass(x) :: ins   => z_cuda_multi_ins
    procedure, pass(x) :: zero  => z_cuda_multi_zero
    procedure, pass(x) :: asb   => z_cuda_multi_asb
    procedure, pass(x) :: free  => z_cuda_multi_free

    !
    ! Basic info
    !
    procedure, pass(x) :: get_nrows => z_cuda_multi_get_nrows
    procedure, pass(x) :: get_ncols => z_cuda_multi_get_ncols
    procedure, nopass  :: get_fmt   => z_cuda_multi_get_fmt

    !
    ! Sync: centerpiece of handling of external storage.
    !
    procedure, pass(x) :: sync        => z_cuda_multi_sync
    procedure, pass(x) :: sync_space  => z_cuda_multi_sync_space
    procedure, pass(x) :: is_host     => z_cuda_multi_is_host
    procedure, pass(x) :: is_dev      => z_cuda_multi_is_dev
    procedure, pass(x) :: is_sync     => z_cuda_multi_is_sync
    procedure, pass(x) :: set_host    => z_cuda_multi_set_host
    procedure, pass(x) :: set_dev     => z_cuda_multi_set_dev
    procedure, pass(x) :: set_sync    => z_cuda_multi_set_sync

    !
    ! Set/get data from/to an external array
    !
    procedure, pass(x) :: set_scal  => z_cuda_multi_set_scal
    procedure, pass(x) :: set_vect  => z_cuda_multi_set_vect
    procedure, pass(x) :: trsm => z_cuda_mvect_trsm
    procedure, nopass :: has_device_qr => z_cuda_has_device_qr
    procedure, pass(x) :: device_qr => z_cuda_device_qr

    ! 
    ! AXPY - like operations 
    ! 
    ! single column export as vector
    procedure, pass(x) :: extract_col   => z_cuda_mvect_extract_col
    ! two term operations - indexed and full versions
    procedure, pass(y) :: axpby_v_i     => z_cuda_mvect_axpby_v_idxs
    procedure, pass(y) :: axpby_v_f     => z_cuda_mvect_axpby_v_full
    procedure, pass(y) :: axpby_m_i     => z_cuda_mvect_axpby_m_idxs
    procedure, pass(y) :: axpby_m_f     => z_cuda_mvect_axpby_m_full
    ! two term operations with separate output mv
    procedure, pass(z) :: axpby_m_f_o   => z_cuda_mvect_axpby_m_full_out
    ! three term operations
    procedure, pass(z) :: axpbycz_vv    => z_cuda_mvect_axpbycz_vv
    procedure, pass(z) :: axpbycz_mv    => z_cuda_mvect_axpbycz_mv
    procedure, pass(z) :: axpbycz_mm_i  => z_cuda_mvect_axpbycz_mm_idxs
    procedure, pass(z) :: axpbycz_mm_f  => z_cuda_mvect_axpbycz_mm_full
    ! three term operations with separate output mv
    procedure, pass(w) :: axpbycz_mm_o  => z_cuda_mvect_axpbycz_mm_out
    ! linear combinations of columns of the multivector (rename?)
    procedure, pass(x) :: colspan1D     => z_cuda_mvect_colspan1D
    procedure, pass(x) :: colspan2D     => z_cuda_mvect_colspan2D

    ! 
    ! DOT - like operations 
    !
    procedure, pass(x) :: dot_mm  => z_cuda_mvect_dot_mm
    procedure, pass(x) :: dot_mv  => z_cuda_mvect_dot_mv

    !
    ! Element wise multiplications 
    !
    ! two input with in place output
    procedure, pass(y) :: mlt_v_f    => z_cuda_mvect_mlt_v_full
    procedure, pass(y) :: mlt_v_i    => z_cuda_mvect_mlt_v_idxs
    procedure, pass(y) :: mlt_m_f    => z_cuda_mvect_mlt_m_full
    procedure, pass(y) :: mlt_m_i    => z_cuda_mvect_mlt_m_idxs
    ! two input with separate output
    procedure, pass(z) :: mlt_vv_f_o  => z_cuda_mvect_mlt_vv_full_out
    procedure, pass(z) :: mlt_vv_i_o  => z_cuda_mvect_mlt_vv_idxs_out
    procedure, pass(z) :: mlt_vm_f_o  => z_cuda_mvect_mlt_vm_full_out
    procedure, pass(z) :: mlt_vm_i_o  => z_cuda_mvect_mlt_vm_idxs_out
    procedure, pass(z) :: mlt_mm_f_o  => z_cuda_mvect_mlt_mm_full_out
    procedure, pass(z) :: mlt_mm_i_o  => z_cuda_mvect_mlt_mm_idxs_out
    ! Element wise multiplication operations with externel vector output
    procedure, pass(y) :: mlt_vm_e    => z_cuda_mvect_mlt_vm_ext
    procedure, pass(y) :: mlt_mm_e    => z_cuda_mvect_mlt_mm_ext

    !
    ! Scaling and norms
    !
    procedure, pass(x) :: nrm2_f  => z_cuda_mvect_nrm2_full
    procedure, pass(x) :: nrm2_i  => z_cuda_mvect_nrm2_idxs
    
    ! OLD ones
    procedure, pass(x) :: scal     => z_cuda_mvect_scal
    procedure, pass(x) :: amax     => z_cuda_mvect_amax
    procedure, pass(x) :: asum     => z_cuda_mvect_asum
    procedure, pass(x) :: absval1  => z_cuda_mvect_absval1
    procedure, pass(x) :: absval2  => z_cuda_mvect_absval2

    !!$ procedure, pass(x) :: gthzv_x  => z_cuda_multi_gthzv_x
    !!$ procedure, pass(y) :: sctb     => z_cuda_multi_sctb
    !!$ procedure, pass(y) :: sctb_x   => z_cuda_multi_sctb_x

    !
    ! Halo exchange
    !
    procedure, pass(x) :: new_buffer        => z_cuda_multi_new_buffer
    procedure, nopass  :: device_wait       => z_cuda_multi_device_wait
    procedure, pass(x) :: free_buffer       => z_cuda_multi_free_buffer
    procedure, pass(x) :: maybe_free_buffer => z_cuda_multi_maybe_free_buffer
    procedure, pass(x) :: gthzbuf           => z_cuda_multi_gthzbuf
    procedure, pass(x) :: gthzbuf_col       => z_cuda_multi_gthzbuf_col
    procedure, pass(y) :: sctb_buf          => z_cuda_multi_sctb_buf
    procedure, pass(y) :: sctb_buf_col      => z_cuda_multi_sctb_buf_col
    procedure, pass(x) :: dev_comm       => z_cuda_multi_dev_comm
    procedure, pass(x) :: comm_buf_ptr   => z_cuda_multi_comm_buf_ptr
    procedure, pass(x) :: comm_buf_copy  => z_cuda_multi_comm_buf_copy
    final :: z_cuda_multi_vect_finalize
  end type psb_z_multivect_cuda

  public  :: psb_z_multivect_cuda
  private :: mconstructor
  interface psb_z_multivect_cuda
    module procedure mconstructor
  end interface

contains
  function mconstructor(x) result(this)
    complex(psb_dpk_)  :: x(:, :)
    type(psb_z_multivect_cuda)  :: this

    integer(psb_ipk_) :: info

    this%v = x
    call this%asb(size(x, 1), size(x, 2), info)
  end function mconstructor
    
  !!$  subroutine z_cuda_multi_gthzv_x(i, n, idx, x, y)
  !!$    use psi_serial_mod
  !!$    integer(psb_ipk_) :: i, n
  !!$    class(psb_i_base_multivect_type) :: idx
  !!$    complex(psb_dpk_) ::  y(:)
  !!$    class(psb_z_multivect_cuda) :: x
  !!$
  !!$    select type(ii => idx) 
  !!$    class is (psb_i_vect_cuda) 
  !!$      if(ii%is_host()) call ii%sync()
  !!$      if(x%is_host())  call x%sync()
  !!$
  !!$      if(allocated(x%buffer)) then 
  !!$        if(size(x%buffer) < n) then 
  !!$          call inner_unregister(x%buffer)
  !!$          deallocate(x%buffer, stat = info)
  !!$        end if
  !!$      end if
  !!$      
  !!$      if(.not. allocated(x%buffer)) then
  !!$        allocate(x%buffer(n), stat = info)
  !!$        if(info == psb_success_) info = inner_register(x%buffer, x%dt_buf)        
  !!$      endif
  !!$      info = igathMultiVecDeviceDoubleComplex(x%deviceVect, &
  !!$           & 0, i, n, ii%deviceVect, x%dt_buf, 1)
  !!$      call psb_cudaSync()
  !!$      y(1:n) = x%buffer(1:n)
  !!$      
  !!$    class default
  !!$      call x%gth(n, ii%v(i:), y)
  !!$    end select
  !!$  end subroutine z_cuda_multi_gthzv_x

  !!$  subroutine z_cuda_multi_sctb(n, idx, x, beta, y)
  !!$    implicit none
  !!$    !use psb_const_mod
  !!$    integer(psb_ipk_)     :: n, idx(:)
  !!$    complex(psb_dpk_)        :: beta, x(:)
  !!$    class(psb_z_multivect_cuda) :: y
  !!$    integer(psb_ipk_)     :: info
  !!$
  !!$    if(n == 0) return
  !!$    
  !!$    if(y%is_dev())  call y%sync()
  !!$          
  !!$    call y%psb_z_base_multivect_type%sctb(n, idx, x, beta)
  !!$    call y%set_host()
  !!$  end subroutine z_cuda_multi_sctb

  !!$  subroutine z_cuda_multi_sctb_x(i, n, idx, x, beta, y)
  !!$    use psi_serial_mod
  !!$    integer(psb_ipk_) :: i, n
  !!$    class(psb_i_base_multivect_type) :: idx
  !!$    complex(psb_dpk_) :: beta, x(:)
  !!$    class(psb_z_multivect_cuda) :: y
  !!$
  !!$    select type(ii => idx) 
  !!$    class is (psb_i_vect_cuda) 
  !!$      if(ii%is_host()) call ii%sync()
  !!$      if(y%is_host())  call y%sync()
  !!$
  !!$      if(allocated(y%buffer)) then 
  !!$        if(size(y%buffer) < n) then 
  !!$          call inner_unregister(y%buffer)
  !!$          deallocate(y%buffer, stat = info)
  !!$        end if
  !!$      end if
  !!$      
  !!$      if(.not. allocated(y%buffer)) then
  !!$        allocate(y%buffer(n), stat = info)
  !!$        if(info == psb_success_) info = inner_register(y%buffer, y%dt_buf)        
  !!$      endif
  !!$      y%buffer(1:n) = x(1:n) 
  !!$      info = iscatMultiVecDeviceDoubleComplex(y%deviceVect, &
  !!$           & 0, i, n, ii%deviceVect, y%dt_buf, 1, beta)
  !!$
  !!$      call y%set_dev()
  !!$      call psb_cudaSync()   
  !!$      
  !!$    class default
  !!$      call y%sct(n, ii%v(i:), x, beta)
  !!$    end select
  !!$  end subroutine z_cuda_multi_sctb_x

  subroutine z_cuda_multi_bld_x(x, this)
    use psb_base_mod
    class(psb_z_multivect_cuda), intent(inout)  :: x
    complex(psb_dpk_), intent(in)                  :: this(:, :)

    integer(psb_ipk_) :: info, m, n
    m = size(this, 1)
    n = size(this, 2)
    x%m_nrows = m
    x%m_ncols = n
    call psb_realloc(m, n, x%v, info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'z_cuda_multi_bld_x', &
           & i_err = (/size(this, 1), size(this, 2), izero, izero, izero, izero/))
    end if
    x%v(1 : m, 1 : n)  = this(1 : m, 1 : n) 
    call x%set_host()
    call x%sync()
  end subroutine z_cuda_multi_bld_x

  !
  ! Build an M x N multivector directly on the device, as z_cuda_bld_mn. The
  ! device array is allocated and zeroed there, the host copy (pitch x count,
  ! the layout sync expects) is allocated but not touched. The result is zero
  ! with or without SCRATCH.
  !
  subroutine z_cuda_multi_bld_n(x, m, n, scratch)
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: m, n
    logical, intent(in), optional :: scratch

    integer(psb_ipk_) :: info, host_pitch, host_count

    info = psb_success_
    x%m_nrows = m
    x%m_ncols = n
    if(c_associated(x%deviceVect)) then
      call freeMultiVecDevice(x%deviceVect)
      x%deviceVect = c_null_ptr
    end if
    info = FallocMultiVecDevice(x%deviceVect, n, m, spgpu_type_complex_double)
    if(info == spgpu_outofmem) info = psb_err_alloc_request_
    if(info == psb_success_) then
      host_pitch = getMultiVecDevicePitch(x%deviceVect)
      host_count = getMultiVecDeviceCount(x%deviceVect)
      if(allocated(x%v)) deallocate(x%v, stat = info)
      if(info == psb_success_) allocate(x%v(host_pitch, host_count), stat = info)
    end if
    if(info == psb_success_) then
      call x%set_dev()
      call x%zero()
    else
      call psb_errpush(psb_err_alloc_request_, 'z_cuda_multi_bld_n', i_err = (/m, n, n, n, n/))
    end if
  end subroutine z_cuda_multi_bld_n
  
  subroutine z_cuda_multi_all(m, n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_z_multivect_cuda), intent(out)  :: x
    integer(psb_ipk_), intent(out)            :: info
    
    call psb_realloc(m, n, x%v, info, pad = zzero)
    x%m_nrows = m
    x%m_ncols = n
    if(info == psb_success_) call x%set_host()
    if(info == psb_success_) call x%sync_space(info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'z_cuda_multi_all', i_err = (/m, n, n, n, n/))
    end if
  end subroutine z_cuda_multi_all

  subroutine z_cuda_multi_ins(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: n, dupl, maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    complex(psb_dpk_), intent(in)                  :: val(:, :)
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(x%is_dev()) call x%sync()
    call x%psb_z_base_multivect_type%ins(n, irl, val, dupl, maxr, info)
    call x%set_host()
  end subroutine z_cuda_multi_ins

  !
  ! With a device copy the zeroing is performed on the device and the device copy
  ! becomes the valid one, so there is no host traffic and no copy at the next
  ! device use.
  ! The whole pitch x count array is set, so the padding is zero too. Arrays
  ! beyond the int range of the device kernel are zeroed on the host as before.
  !
  subroutine z_cuda_multi_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x

    integer(psb_epk_) :: num_elements
    integer(psb_ipk_) :: info

    num_elements = -1
    if(c_associated(x%deviceVect)) &
      & num_elements = int(getMultiVecDevicePitch(x%deviceVect), psb_epk_) * getMultiVecDeviceCount(x%deviceVect)
    if((num_elements >= 0) .and. (num_elements <= huge(1_c_int))) then
      info = psb_success_
      if(num_elements > 0) info = setScalDevice(zzero, 1, int(num_elements, c_int), 1, x%deviceVect)
      if(info == psb_success_) then
        call x%set_dev()
        return
      end if
    end if
    if(allocated(x%v)) x%v = zzero
    call x%set_host()
  end subroutine z_cuda_multi_zero

  subroutine z_cuda_multi_asb(m, n, x, info, scratch)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info
    logical, intent(in), optional               :: scratch

    integer(psb_ipk_) :: nd, nc

    info = psb_success_
    x%m_nrows = m
    x%m_ncols = n
    if(x%is_host()) then 
      call x%psb_z_base_multivect_type%asb(m, n, info, scratch)
      if(info == psb_success_) call x%sync_space(info)
    else if(x%is_dev()) then 
      nd = getMultiVecDevicePitch(x%deviceVect)
      nc = getMultiVecDeviceCount(x%deviceVect)
      if((nd < m) .or. (nc < n)) then 
        call x%sync()
        call x%psb_z_base_multivect_type%asb(m, n, info)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()
      end if
    end if
  end subroutine z_cuda_multi_asb

  subroutine z_cuda_multi_device_wait()
    call psb_cudaSync()
  end subroutine z_cuda_multi_device_wait

  !
  ! Communication buffer. COMBUF holds N*NCOLS entries; with UVA it stays
  ! registered between exchanges, because pinning is expensive and the device
  ! may be reading it until device_wait. Registered memory must not move, so it
  ! is released and registered again only when it has to grow.
  !
  subroutine z_cuda_multi_new_buffer(n, x, info)
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)              :: n
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    integer(psb_ipk_) :: nb

    info = psb_success_
    nb   = n * x%get_ncols()
    if (x%dc_held) return
    if(psb_cuda_DeviceHasUVA()) then
      if(allocated(x%combuf)) then
        if(size(x%combuf) < nb) then
          if(c_associated(x%dt_p_buf)) call inner_unregister(x%combuf)
          x%dt_p_buf = c_null_ptr
          deallocate(x%combuf, stat = info)
        end if
      end if
      if(.not. allocated(x%combuf)) then
        if(info == psb_success_) call psb_realloc(nb, x%combuf, info)
        if(info == psb_success_) info = inner_register(x%combuf, x%dt_p_buf)
      end if
    else
      call psb_realloc(nb, x%combuf, info)
      if(c_associated(x%dt_buf) .and. (x%dt_buf_sz < nb)) then
        call freeDoubleComplex(x%dt_buf)
        x%dt_buf    = c_null_ptr
        x%dt_buf_sz = 0
      end if
      if((info == psb_success_) .and. (.not. c_associated(x%dt_buf))) then
        info = allocateDoubleComplex(x%dt_buf, nb)
        if(info == psb_success_) x%dt_buf_sz = nb
      end if
    end if
    if(c_associated(x%i_buf) .and. (x%i_buf_sz < n)) then
      call freeInt(x%i_buf)
      x%i_buf    = c_null_ptr
      x%i_buf_sz = 0
    end if
    if((info == psb_success_) .and. (.not. c_associated(x%i_buf))) then
      info = allocateInt(x%i_buf, n)
      if(info == psb_success_) x%i_buf_sz = n
    end if
    if(info /= psb_success_) call psb_errpush(psb_err_alloc_dealloc_, 'z_cuda_multi_new_buffer')
    if(info == psb_success_) call z_cuda_multi_comm_buf_acquire(x, nb)
  end subroutine z_cuda_multi_new_buffer

  subroutine z_cuda_multi_maybe_free_buffer(x, info)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    info = psb_success_
    if (x%dc_held) return
    call z_cuda_multi_comm_buf_release(x)
    if(psb_cuda_get_maybe_free_buffer()) call x%free_buffer(info)
  end subroutine z_cuda_multi_maybe_free_buffer

  subroutine z_cuda_multi_free_buffer(x, info)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    info = psb_success_
    call z_cuda_multi_comm_buf_release(x)
    if(allocated(x%combuf)) then
      if(c_associated(x%dt_p_buf)) call inner_unregister(x%combuf)
      deallocate(x%combuf, stat = info)
    end if
    x%dt_p_buf = c_null_ptr
    if(c_associated(x%dt_buf)) call freeDoubleComplex(x%dt_buf)
    x%dt_buf    = c_null_ptr
    x%dt_buf_sz = 0
    if(c_associated(x%i_buf)) call freeInt(x%i_buf)
    x%i_buf    = c_null_ptr
    x%i_buf_sz = 0
  end subroutine z_cuda_multi_free_buffer

  !
  ! Gather one column from the device into COMBUF(IXB:IXB+N-1); the indices are
  ! IDX(I:I+N-1). With UVA the data is complete only after device_wait.
  ! With CUDA-aware MPI (DC_ON) the gather goes to the same position of the
  ! device buffer DC_BUF, where MPI reads it, and COMBUF is not touched.
  !
  subroutine z_cuda_multi_dev_gth(i, ixb, n, idx, col, x)
    implicit none
    integer(psb_ipk_), intent(in) :: i, ixb, col
    integer(psb_mpk_), intent(in) :: n
    class(psb_i_base_vect_type)   :: idx
    class(psb_z_multivect_cuda)   :: x

    type(c_ptr) :: hbuf
    logical     :: uva
    integer     :: info

    if(n <= 0) return
    info = psb_success_
    uva  = psb_cuda_DeviceHasUVA()
    hbuf = x%dt_buf
    if(uva) hbuf = x%dt_p_buf
    if(x%dc_on) hbuf = x%dc_buf
    select type(ii => idx)
      class is (psb_i_vect_cuda)
        if(ii%is_host()) call ii%sync()
        info = igathMultiVecDeviceDoubleComplexVecIdx(x%deviceVect, col - 1, n, i, ii%deviceVect, ixb, hbuf, 1)
        
      class default
        info = writeInt(i, x%i_buf, ii%v(i:), n, 1)
        if(info == psb_success_) info = igathMultiVecDeviceDoubleComplex(x%deviceVect, col - 1, n, i, x%i_buf, ixb, hbuf, 1)
    end select
    if((info == psb_success_) .and. (.not. uva) .and. (.not. x%dc_on)) &
         & info = readDoubleComplex(ixb, x%dt_buf, x%combuf(ixb:), n, 1)
    if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'z_cuda_multi_dev_gth')
  end subroutine z_cuda_multi_dev_gth

  !
  ! Scatter COMBUF(IYB:IYB+N-1) into one column on the device; with DC_ON
  ! the received data are already in DC_BUF(IYB:IYB+N-1).
  !
  subroutine z_cuda_multi_dev_sct(i, iyb, n, idx, col, beta, y)
    implicit none
    integer(psb_ipk_), intent(in) :: i, iyb, col
    integer(psb_mpk_), intent(in) :: n
    class(psb_i_base_vect_type)   :: idx
    complex(psb_dpk_), intent(in)    :: beta
    class(psb_z_multivect_cuda)   :: y

    type(c_ptr) :: hbuf
    integer     :: info

    if(n <= 0) return
    info = psb_success_
    if(y%dc_on) then
      hbuf = y%dc_buf
    else if(psb_cuda_DeviceHasUVA()) then
      hbuf = y%dt_p_buf
    else
      hbuf = y%dt_buf
      info = writeDoubleComplex(iyb, y%dt_buf, y%combuf(iyb:), n, 1)
    end if
    if(info == psb_success_) then
      ! The interface names the third and fourth arguments FIRST and N, the C
      ! routine takes N and FIRST: they are passed by position, as elsewhere.
      select type(ii => idx)
        class is (psb_i_vect_cuda)
          if(ii%is_host()) call ii%sync()
          info = iscatMultiVecDeviceDoubleComplexVecIdx(y%deviceVect, col - 1, n, i, ii%deviceVect, iyb, hbuf, 1, beta)
        class default
          info = writeInt(i, y%i_buf, ii%v(i:), n, 1)
          if(info == psb_success_) info = iscatMultiVecDeviceDoubleComplex(y%deviceVect, col - 1, n, i, y%i_buf, iyb, hbuf, 1, beta)
      end select
    end if
    if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'z_cuda_multi_dev_sct')
  end subroutine z_cuda_multi_dev_sct

  !
  ! Gather: use the device only when it holds the valid copy; the host path
  ! avoids moving the whole multivector just to read a few entries.
  ! With DC_ON MPI reads the device buffer: gather there whenever the device
  ! copy is valid (also in the sync state), else gather on the host and copy
  ! the gathered entries to DC_BUF.
  !
  subroutine z_cuda_multi_gthzbuf(i, ixb, n, idx, x)
    implicit none
    integer(psb_ipk_)           :: i, ixb
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_z_multivect_cuda) :: x
    integer(psb_ipk_) :: j, info

    if(.not. allocated(x%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'gthzbuf')
      return
    end if
    if(x%is_dev() .or. (x%dc_on .and. (.not. x%is_host()))) then
      do j = 1, x%get_ncols()
        call z_cuda_multi_dev_gth(i, ixb + (j - 1)*n, n, idx, j, x)
      end do
    else
      call x%psb_z_base_multivect_type%gthzbuf(i, ixb, n, idx)
      if(x%dc_on .and. (n > 0)) then
        info = writeDoubleComplex(ixb, x%dc_buf, x%combuf(ixb:), n*x%get_ncols(), 1)
        if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'gthzbuf')
      end if
    end if
  end subroutine z_cuda_multi_gthzbuf

  subroutine z_cuda_multi_gthzbuf_col(i, ixb, n, idx, col, x)
    implicit none
    integer(psb_ipk_)           :: i, ixb, col
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_z_multivect_cuda) :: x
    integer(psb_ipk_) :: info

    if(.not. allocated(x%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'gthzbuf_col')
      return
    end if
    if(x%is_dev() .or. (x%dc_on .and. (.not. x%is_host()))) then
      call z_cuda_multi_dev_gth(i, ixb, n, idx, col, x)
    else
      call x%psb_z_base_multivect_type%gthzbuf_col(i, ixb, n, idx, col)
      if(x%dc_on .and. (n > 0)) then
        info = writeDoubleComplex(ixb, x%dc_buf, x%combuf(ixb:), n, 1)
        if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'gthzbuf_col')
      end if
    end if
  end subroutine z_cuda_multi_gthzbuf_col

  !
  ! Scatter: update every copy that is valid, and leave the state unchanged.
  ! In the sync state both copies are updated, so neither is invalidated.
  ! The parent routine is called on the host copy only when that copy is valid.
  ! With DC_ON the received data are in DC_BUF: they are copied to COMBUF only
  ! when the host copy has to be updated.
  !
  subroutine z_cuda_multi_sctb_buf(i, iyb, n, idx, beta, y)
    implicit none
    integer(psb_ipk_)           :: i, iyb
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_)              :: beta
    class(psb_z_multivect_cuda) :: y

    integer(psb_ipk_) :: j, info
    logical           :: was_sync

    if(.not. allocated(y%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'sctb_buf')
      return
    end if
    was_sync = y%is_sync()
    if(.not. y%is_host()) then
      do j = 1, y%get_ncols()
        call z_cuda_multi_dev_sct(i, iyb + (j - 1)*n, n, idx, j, beta, y)
      end do
    end if
    if(.not. y%is_dev()) then
      if(y%dc_on .and. (n > 0)) then
        info = readDoubleComplex(iyb, y%dc_buf, y%combuf(iyb:), n*y%get_ncols(), 1)
        if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'sctb_buf')
      end if
      call y%psb_z_base_multivect_type%sctb_buf(i, iyb, n, idx, beta)
    end if
    if(was_sync) call y%set_sync()
  end subroutine z_cuda_multi_sctb_buf

  subroutine z_cuda_multi_sctb_buf_col(i, iyb, n, idx, col, beta, y)
    implicit none
    integer(psb_ipk_)           :: i, iyb, col
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    complex(psb_dpk_)              :: beta
    class(psb_z_multivect_cuda) :: y
    
    logical           :: was_sync
    integer(psb_ipk_) :: info

    if(.not. allocated(y%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'sctb_buf_col')
      return
    end if
    was_sync = y%is_sync()
    if(.not. y%is_host()) call z_cuda_multi_dev_sct(i, iyb, n, idx, col, beta, y)
    if(.not. y%is_dev()) then
      if(y%dc_on .and. (n > 0)) then
        info = readDoubleComplex(iyb, y%dc_buf, y%combuf(iyb:), n, 1)
        if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'sctb_buf_col')
      end if
      call y%psb_z_base_multivect_type%sctb_buf_col(i, iyb, n, idx, col, beta)
    end if
    if(was_sync) call y%set_sync()
  end subroutine z_cuda_multi_sctb_buf_col

  !
  !> \brief As z_cuda_comm_buf_acquire, for a multivector.
  !! \param x  multivector of the exchange
  !! \param n  number of entries sent and received by the exchange (all the
  !!           columns)
  !
  subroutine z_cuda_multi_comm_buf_acquire(x, n)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)              :: n

    call z_cuda_multi_comm_buf_release(x)
    if(.not. psb_cuda_get_dev_comm()) return
    x%dc_on = psb_cuda_comm_buf_acquire(int(max(n,1), c_size_t) * int((2*psb_sizeof_dp), c_size_t), x%dc_buf)
  end subroutine z_cuda_multi_comm_buf_acquire

  !
  !> \brief As z_cuda_comm_buf_release, for a multivector.
  !! \param x  multivector of the exchange
  !
  subroutine z_cuda_multi_comm_buf_release(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x

    if(x%dc_held) return
    if(x%dc_on) call psb_cuda_comm_buf_release()
    x%dc_on  = .false.
    x%dc_buf = c_null_ptr
  end subroutine z_cuda_multi_comm_buf_release

  function z_cuda_multi_dev_comm(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    logical :: res

    res = x%dc_on
  end function z_cuda_multi_dev_comm

  ! Device buffer while held (new_buffer/maybe_free_buffer), else host COMBUF
  function z_cuda_multi_comm_buf_ptr(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in), target :: x
    type(c_ptr) :: res

    if(x%dc_on) then
      res = x%dc_buf
    else
      res = c_null_ptr
      if(allocated(x%combuf)) then
        if(size(x%combuf) > 0) res = c_loc(x%combuf)
      end if
    end if
  end function z_cuda_multi_comm_buf_ptr

  subroutine z_cuda_multi_comm_buf_copy(x, dst, src, n)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)              :: dst, src, n

    integer(psb_ipk_) :: info

    if(n <= 0) return
    if(x%dc_on) then
      info = copyDeviceRange(x%dc_buf, dst, src, n, int((2*psb_sizeof_dp), c_int))
      if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, &
                                                & 'z_cuda_multi_comm_buf_copy')
    else
      x%combuf(dst : dst+n-1) = x%combuf(src : src+n-1)
    end if
  end subroutine z_cuda_multi_comm_buf_copy

  subroutine z_cuda_multi_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info
    
    info = psb_success_
    call x%free_buffer(info)
    if(c_associated(x%deviceVect)) then 
      call freeMultiVecDevice(x%deviceVect)
      x%deviceVect = c_null_ptr
    end if

    if(allocated(x%buffer)) then 
      !!$ call inner_unregister(x%buffer)
      deallocate(x%buffer, stat = info)
    end if

    if(allocated(x%v)) deallocate(x%v, stat = info)
    call x%set_sync()
  end subroutine z_cuda_multi_free

  function z_cuda_multi_get_nrows(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%m_nrows
  end function z_cuda_multi_get_nrows
  
  function z_cuda_multi_get_ncols(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%m_ncols
  end function z_cuda_multi_get_ncols

  function z_cuda_multi_get_fmt() result(res)
    implicit none
    character(len=5) :: res
    res = 'zGPU'
  end function z_cuda_multi_get_fmt

  subroutine z_cuda_multi_sync(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout)  :: x

    integer(psb_ipk_) :: n, info
    info = psb_success_

    if(x%is_host()) then 
      if(.not. c_associated(x%deviceVect)) call x%sync_space(info)
      if(info == psb_success_) info = writeMultiVecDevice(x%deviceVect, x%v, size(x%v, 1))
    else if(x%is_dev()) then 
      info = readMultiVecDevice(x%deviceVect, x%v, size(x%v, 1))
    end if

    if(info == psb_success_) call x%set_sync()

    if(info /= psb_success_) then
      info = psb_err_internal_error_
      call psb_errpush(info, 'z_cuda_multi_sync')
    end if
  end subroutine z_cuda_multi_sync

  subroutine z_cuda_multi_sync_space(x, info)
    use psb_realloc_mod
    implicit none
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info 

    integer(psb_ipk_) :: mh, nh, md, nd

    info = psb_success_

    if(allocated(x%v)) then 
      mh = size(x%v, 1)
      nh = size(x%v, 2)
    else
      mh = 0
      nh = 0
    end if

    if(x%is_host()) then 
      if(c_associated(x%deviceVect)) then 
        md = getMultiVecDevicePitch(x%deviceVect)
        nd = getMultiVecDeviceCount(x%deviceVect)
        if((md < mh) .or. (nd < nh)) then 
          call freeMultiVecDevice(x%deviceVect)
          x%deviceVect = c_null_ptr
        end if
      end if

      if(.not. c_associated(x%deviceVect)) then 
        info = FallocMultiVecDevice(x%deviceVect, nh, mh, spgpu_type_complex_double)
        if(info == psb_success_) call psb_realloc(getMultiVecDevicePitch(x%deviceVect), &
                          & getMultiVecDeviceCount(x%deviceVect), x%v, info, pad = zzero)
        if(info /= psb_success_) then 
          !!$ write(0, *) 'Error from FallocMultiVecDevice', info, n
          if(info == spgpu_outofmem) info = psb_err_alloc_request_
        end if
      end if
    else if(x%is_dev()) then 
      md = getMultiVecDevicePitch(x%deviceVect)
      nd = getMultiVecDeviceCount(x%deviceVect)
      if((mh /= md) .or. (nh /= nd)) then 
        call psb_realloc(getMultiVecDevicePitch(x%deviceVect), &
                          & getMultiVecDeviceCount(x%deviceVect), x%v, info, pad = zzero)
      end if
    end if
  end subroutine z_cuda_multi_sync_space

  function z_cuda_multi_is_dev(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    logical :: res
  
    res = (x%state == is_dev)
  end function z_cuda_multi_is_dev
  
  function z_cuda_multi_is_host(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_host)
  end function z_cuda_multi_is_host

  function z_cuda_multi_is_sync(x) result(res)
    implicit none
    class(psb_z_multivect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_sync)
  end function z_cuda_multi_is_sync

  subroutine z_cuda_multi_set_host(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    
    x%state = is_host
  end subroutine z_cuda_multi_set_host

  subroutine z_cuda_multi_set_dev(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    
    x%state = is_dev
  end subroutine z_cuda_multi_set_dev

  subroutine z_cuda_multi_set_sync(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout) :: x
    
    x%state = is_sync
  end subroutine z_cuda_multi_set_sync

  !!$  function z_cuda_multi_dot_v(n, x, y) result(res)
  !!$    implicit none
  !!$    class(psb_z_multivect_cuda), intent(inout)       :: x
  !!$    class(psb_z_base_multivect_type), intent(inout) :: y
  !!$    integer(psb_ipk_), intent(in)              :: n
  !!$    complex(psb_dpk_)                :: res
  !!$    complex(psb_dpk_), external      :: zdot
  !!$    integer(psb_ipk_) :: info
  !!$    
  !!$    res = zzero
  !!$    !
  !!$    ! Note: this is the gpu implementation.
  !!$    !  When we get here, we are sure that X is of
  !!$    !  TYPE psb_z_vect
  !!$    !
  !!$    select type(yy => y)
  !!$    type is (psb_z_base_multivect_type)
  !!$      if(x%is_dev()) call x%sync()
  !!$      res = zdot(n, x%v, 1, yy%v, 1)
  !!$    type is (psb_z_multivect_cuda)
  !!$      if(x%is_host()) call x%sync()
  !!$      if(yy%is_host()) call yy%sync()
  !!$      info = dotMultiVecDevice(res, n, x%deviceVect, yy%deviceVect)
  !!$      if(info /= psb_success_) then 
  !!$        info = psb_err_internal_error_
  !!$        call psb_errpush(info, 'z_cuda_multi_dot_v')
  !!$      end if
  !!$
  !!$    class default
  !!$      ! y%sync is done in dot_a
  !!$      call x%sync()      
  !!$      res = y%dot(n, x%v)
  !!$    end select
  !!$  end function z_cuda_multi_dot_v

  !!$  function z_cuda_multi_dot_a(n, x, y) result(res)
  !!$    implicit none
  !!$    class(psb_z_multivect_cuda), intent(inout) :: x
  !!$    complex(psb_dpk_), intent(in)           :: y(:)
  !!$    integer(psb_ipk_), intent(in)        :: n
  !!$    complex(psb_dpk_)                :: res
  !!$    complex(psb_dpk_), external      :: zdot
  !!$    
  !!$    if(x%is_dev()) call x%sync()
  !!$    res = zdot(n, y, 1, x%v, 1)
  !!$  end function z_cuda_multi_dot_a
  
  !!$  subroutine z_cuda_multi_axpby_v(m, alpha, x, beta, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)              :: m
  !!$    class(psb_z_base_multivect_type), intent(inout) :: x
  !!$    class(psb_z_multivect_cuda), intent(inout)       :: y
  !!$    complex(psb_dpk_), intent (in)                :: alpha, beta
  !!$    integer(psb_ipk_), intent(out)             :: info
  !!$    integer(psb_ipk_) :: nx, ny
  !!$
  !!$    info = psb_success_
  !!$
  !!$    select type(xx => x)
  !!$    type is (psb_z_base_multivect_type)
  !!$      if((beta /= zzero).and.(y%is_dev()))&
  !!$           & call y%sync()
  !!$      call psb_geaxpby(m, alpha, xx%v, beta, y%v, info)
  !!$      call y%set_host()
  !!$    type is (psb_z_multivect_cuda)
  !!$      ! Do something different here 
  !!$      if((beta /= zzero).and.y%is_host())&
  !!$           &  call y%sync()
  !!$      if(xx%is_host()) call xx%sync()
  !!$      nx = getMultiVecDeviceSize(xx%deviceVect)
  !!$      ny = getMultiVecDeviceSize(y%deviceVect)
  !!$      if((nx<m).or.(ny<m)) then
  !!$        info = psb_err_internal_error_
  !!$        info = psb_err_internal_error_
  !!$      else
  !!$        info = axpbyMultiVecDevice(m, alpha, xx%deviceVect, beta, y%deviceVect)
  !!$      end if
  !!$      call y%set_dev()
  !!$    class default
  !!$      call x%sync()
  !!$      call y%axpby(m, alpha, x%v, beta, info)
  !!$    end select
  !!$  end subroutine z_cuda_multi_axpby_v
  
  !!$  subroutine z_cuda_multi_axpby_a(m, alpha, x, beta, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)        :: m
  !!$    complex(psb_dpk_), intent(in)           :: x(:)
  !!$    class(psb_z_multivect_cuda), intent(inout) :: y
  !!$    complex(psb_dpk_), intent (in)          :: alpha, beta
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$
  !!$    if(y%is_dev()) call y%sync()
  !!$    call psb_geaxpby(m, alpha, x, beta, y%v, info)
  !!$    call y%set_host()
  !!$  end subroutine z_cuda_multi_axpby_a
  
  !!$  subroutine z_cuda_multi_mlt_v(x, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    class(psb_z_base_multivect_type), intent(inout) :: x
  !!$    class(psb_z_multivect_cuda), intent(inout)       :: y
  !!$    integer(psb_ipk_), intent(out)             :: info
  !!$
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    n = min(x%get_nrows(), y%get_nrows())
  !!$    select type(xx => x)
  !!$    type is (psb_z_base_multivect_type)
  !!$      if(y%is_dev()) call y%sync()
  !!$      do i=1, n
  !!$        y%v(i) = y%v(i) * xx%v(i)
  !!$      end do
  !!$      call y%set_host()
  !!$    type is (psb_z_multivect_cuda)
  !!$      ! Do something different here 
  !!$      if(y%is_host())  call y%sync()
  !!$      if(xx%is_host()) call xx%sync()
  !!$      info = axyMultiVecDevice(n, zone, xx%deviceVect, y%deviceVect)
  !!$      call y%set_dev()
  !!$    class default
  !!$      call xx%sync()
  !!$      call y%mlt(xx%v, info)
  !!$      call y%set_host()
  !!$    end select
  !!$
  !!$  end subroutine z_cuda_multi_mlt_v
  
  !!$  subroutine z_cuda_multi_mlt_a(x, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    complex(psb_dpk_), intent(in)           :: x(:)
  !!$    class(psb_z_multivect_cuda), intent(inout) :: y
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    call y%sync()
  !!$    call y%psb_z_base_multivect_type%mlt(x, info)
  !!$    call y%set_host()
  !!$  end subroutine z_cuda_multi_mlt_a
  
  !!$  subroutine z_cuda_multi_mlt_a_2(alpha, x, y, beta, z, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    complex(psb_dpk_), intent(in)           :: alpha, beta
  !!$    complex(psb_dpk_), intent(in)           :: x(:)
  !!$    complex(psb_dpk_), intent(in)           :: y(:)
  !!$    class(psb_z_multivect_cuda), intent(inout) :: z
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    if(z%is_dev()) call z%sync()
  !!$    call z%psb_z_base_multivect_type%mlt(alpha, x, y, beta, info)
  !!$    call z%set_host()
  !!$  end subroutine z_cuda_multi_mlt_a_2
  !!$
  !!$  subroutine z_cuda_multi_mlt_v_2(alpha, x, y, beta, z, info, conjgx, conjgy)
  !!$    use psi_serial_mod
  !!$    use psb_string_mod
  !!$    implicit none
  !!$    complex(psb_dpk_), intent(in)                 :: alpha, beta
  !!$    class(psb_z_base_multivect_type), intent(inout) :: x
  !!$    class(psb_z_base_multivect_type), intent(inout) :: y
  !!$    class(psb_z_multivect_cuda), intent(inout)       :: z
  !!$    integer(psb_ipk_), intent(out)             :: info
  !!$    character(len=1), intent(in), optional     :: conjgx, conjgy
  !!$    integer(psb_ipk_) :: i, n
  !!$    logical :: conjgx_, conjgy_
  !!$
  !!$    if(.false.) then 
  !!$      ! These are present just for coherence with the
  !!$      ! complex versions; they do nothing here. 
  !!$      conjgx_=.false.
  !!$      if(present(conjgx)) conjgx_ = (psb_toupper(conjgx)=='C')
  !!$      conjgy_=.false.
  !!$      if(present(conjgy)) conjgy_ = (psb_toupper(conjgy)=='C')
  !!$    end if
  !!$    
  !!$    n = min(x%get_nrows(), y%get_nrows(), z%get_nrows())
  !!$    
  !!$    !
  !!$    ! Need to reconsider BETA in the GPU side
  !!$    !  of things.
  !!$    !
  !!$    info = psb_success_
  !!$    select type(xx => x) 
  !!$    type is (psb_z_multivect_cuda)
  !!$      select type (yy => y) 
  !!$      type is (psb_z_multivect_cuda)
  !!$        if(xx%is_host()) call xx%sync()
  !!$        if(yy%is_host()) call yy%sync()
  !!$        ! Z state is irrelevant: it will be done on the GPU. 
  !!$        info = axybzMultiVecDevice(n, alpha, xx%deviceVect, &
  !!$             & yy%deviceVect, beta, z%deviceVect)
  !!$        call z%set_dev()
  !!$      class default
  !!$        call xx%sync()
  !!$        call yy%sync()
  !!$        call z%psb_z_base_multivect_type%mlt(alpha, xx, yy, beta, info)
  !!$        call z%set_host()
  !!$      end select
  !!$      
  !!$    class default
  !!$      call x%sync()
  !!$      call y%sync()
  !!$      call z%psb_z_base_multivect_type%mlt(alpha, x, y, beta, info)
  !!$      call z%set_host()
  !!$    end select
  !!$  end subroutine z_cuda_multi_mlt_v_2

  subroutine z_cuda_multi_set_scal(x, val, rfirst, rlast)
    class(psb_z_multivect_cuda), intent(inout)  :: x
    complex(psb_dpk_), intent(in)                  :: val
    integer(psb_ipk_), optional :: rfirst, rlast
        
    integer(psb_ipk_) :: info

    if(x%is_dev()) call x%sync()
    call x%psb_z_base_multivect_type%set_scal(val, rfirst = rfirst, rlast = rlast)
    call x%set_host()
  end subroutine z_cuda_multi_set_scal

  subroutine z_cuda_multi_set_vect(x, val)
    class(psb_z_multivect_cuda), intent(inout)  :: x
    complex(psb_dpk_), intent(in)                  :: val(:, :)

    integer(psb_ipk_) :: nr, info

    if(x%is_dev()) call x%sync()
    call x%psb_z_base_multivect_type%set_vect(val)
    call x%set_host()
  end subroutine z_cuda_multi_set_vect

  subroutine z_cuda_mvect_trsm(x, nr, t, info)
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: nr
    complex(psb_dpk_), contiguous, target, intent(in) :: t(:,:)
    integer(psb_ipk_), intent(out) :: info
    integer(c_int) :: status

    info = psb_success_
    if (nr == 0 .or. size(t,1) == 0) return
    if (x%is_host()) then
      call x%sync()
      info = psb_err_internal_error_
      if (.not. x%is_sync()) return
    end if
    status = trsmMultiVecDevice(x%deviceVect, int(nr,c_int), size(t,1,kind=c_int), spgpu_type_complex_double, c_loc(t))
    info = z_cuda_qr_info(status)
    if (info == psb_success_) call x%set_dev()
  end subroutine

  logical function z_cuda_has_device_qr() result(res)
    res = .true.
  end function

  subroutine z_cuda_device_qr(x, rows, r, desc, info, complete, left_rows)
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: rows(:)
    complex(psb_dpk_), intent(inout) :: r(:,:)
    class(*), intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    logical, intent(in) :: complete
    integer(psb_ipk_), intent(in) :: left_rows(:)

    select type (desc)
    type is (psb_desc_type)
      call z_cuda_distributed_qr(x, rows, r, desc, info, complete, left_rows)
    class default
      info = psb_err_invalid_cd_state_
    end select
  end subroutine

  subroutine z_cuda_distributed_qr(x, rows, r, desc, info, complete, left_rows)
    class(psb_z_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in) :: rows(:)
    complex(psb_dpk_), intent(inout) :: r(:,:)
    type(psb_desc_type), intent(in) :: desc
    integer(psb_ipk_), intent(out) :: info
    logical, intent(in) :: complete
    integer(psb_ipk_), intent(in) :: left_rows(:)
    type(psb_ctxt_type) :: ctxt
    type(psb_z_multivect_type) :: q
    type(c_ptr) :: old_device
    class(psb_i_base_vect_type), pointer :: indices
    complex(psb_dpk_), allocatable, target :: root_r(:,:)
    integer(psb_mpk_) :: me, np
    integer(psb_ipk_) :: nc, n, list_size, peers, recv, send
    integer(c_int) :: status, fcomm, root

    ctxt = desc%get_context()
    call psb_info(ctxt, me, np)
    nc = desc%get_local_cols()
    n = x%get_ncols()
    info = psb_success_
    if (np > 1 .and. .not. psb_cuda_get_dev_comm()) info = psb_err_invalid_mvect_state_
    call psb_max(ctxt, info)
    if (info /= psb_success_) then
      call psb_errpush(info, 'psb_geqr', a_err='CUDA-aware MPI required for CUDA QR')
      return
    end if

    if (x%is_host()) then
      call x%sync()
      if (.not. x%is_sync()) info = psb_err_internal_error_
    end if
    if (info == psb_success_) then
      allocate(root_r(n,n), stat=info)
      if (info == psb_success_) allocate(psb_z_multivect_cuda :: q%v, stat=info)
      if (info /= psb_success_) info = psb_err_alloc_dealloc_
    end if
    call psb_max(ctxt, info)
    if (info /= psb_success_) return

    select type (device_q => q%v)
    type is (psb_z_multivect_cuda)
      status = FallocMultiVecDevice(device_q%deviceVect, int(n,c_int), &
        getMultiVecDeviceSize(x%deviceVect), spgpu_type_complex_double)
      info = z_cuda_qr_info(status)
      device_q%m_nrows = x%m_nrows
      device_q%m_ncols = n
      call device_q%set_asb()
      call device_q%set_dev()
      call psb_max(ctxt, info)
      if (info /= psb_success_) return

      fcomm = 0_c_int
      root = 0_c_int
#if !defined(PSB_SERIAL_MPI)
      fcomm = int(psb_get_mpi_comm(ctxt),c_int)
      root = int(psb_get_mpi_rank(ctxt,psb_root_),c_int)
#endif
      status = qrMultiVecDevice(x%deviceVect, device_q%deviceVect, int(rows,c_int), &
        size(rows,kind=c_int), int(n,c_int), int(nc,c_int), spgpu_type_complex_double, &
        merge(1_c_int,0_c_int,desc%is_repl()), fcomm, root, c_loc(root_r), int(left_rows,c_int))
      info = z_cuda_qr_info(status)
      if (info == psb_success_ .and. me == psb_root_) call psb_z_qr_check_rank(root_r, info, complete)
      call psb_max(ctxt, info)
      if (info /= psb_success_) return

      if (np > 1 .and. .not. desc%is_repl()) then
        ! Reserve the shared device buffer before posting any halo messages.
        ! Keep it through both exchanges so neither can stage the payload.
        call desc%get_list_p(psb_comm_mov_, indices, peers, recv, send, info)
        list_size = 0
        if (info == psb_success_) then
          list_size = size(indices%v,kind=psb_ipk_)
          call desc%get_list_p(psb_comm_halo_, indices, peers, recv, send, info)
        end if
        if (info == psb_success_) list_size = max(list_size,size(indices%v,kind=psb_ipk_))
        if (int(list_size,psb_epk_)*n > huge(0_c_int)) info = psb_err_invalid_mvect_size_
        if (info == psb_success_) call device_q%new_buffer(list_size, info)
        if (info == psb_success_) then
          if (.not. device_q%dev_comm()) info = psb_err_alloc_dealloc_
        end if
        call psb_max(ctxt, info)
        device_q%dc_held = device_q%dev_comm()
        if (info == psb_success_) call psb_halo(q, desc, info, data=psb_comm_mov_)
        call psb_max(ctxt, info)
        if (info == psb_success_) call psb_halo(q, desc, info)
        device_q%dc_held = .false.
        call z_cuda_multi_comm_buf_release(device_q)
        call psb_max(ctxt, info)
        if (info /= psb_success_) return
      end if

      old_device = x%deviceVect
      x%deviceVect = device_q%deviceVect
      device_q%deviceVect = old_device
      call x%set_dev()
      r = root_r
    end select
  end subroutine

  integer(psb_ipk_) function z_cuda_qr_info(status) result(info)
    integer(c_int), intent(in) :: status

    select case (status)
    case (spgpu_success)
      info = psb_success_
    case (spgpu_outofmem)
      info = psb_err_alloc_dealloc_
    case default
      info = psb_err_from_subroutine_
    end select
  end function


  subroutine z_cuda_mvect_extract_col(m, alpha, x, idx_x, beta, y, info)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_x
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_multivect_cuda), intent(inout)  :: x
    class(psb_z_base_vect_type), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info

    select type(y)
      type is(psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = axpbyMultiVecDevice(m, alpha, x%deviceVect, idx_x, beta, y%deviceVect)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call x%psb_z_base_multivect_type%axpby(m, alpha, idx_x, beta, y, info)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_extract_col

  subroutine z_cuda_mvect_axpby_v_idxs(m, alpha, x, beta, y, idx_y, info)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_y
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x
    class(psb_z_multivect_cuda), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info

    select type(x)
      type is(psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect, idx_y)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%axpby(m, alpha, x, beta, idx_y, info)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_axpby_v_idxs

  subroutine z_cuda_mvect_axpby_v_full(m, alpha, x, beta, y, info)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x
    class(psb_z_multivect_cuda), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info

    select type(x)
      type is(psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%axpby(m, alpha, x, beta, info)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_axpby_v_full

  subroutine z_cuda_mvect_axpby_m_idxs(m, alpha, x, idx_x, beta, y, idx_y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m, idx_x, idx_y
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x
    class(psb_z_multivect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = axpbyMultiVecDevice(m, alpha, x%deviceVect, idx_x, beta, y%deviceVect, idx_y)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return
    
  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%axpby(m, alpha, x, idx_x, beta, idx_y, info)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_axpby_m_idxs

  subroutine z_cuda_mvect_axpby_m_full(m, alpha, x, beta, y, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x
    class(psb_z_multivect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%axpby(m, alpha, x, beta, info)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_axpby_m_full

  subroutine z_cuda_mvect_axpby_m_full_out(m, alpha, x, beta, y, z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x, y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect, z%deviceVect)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call z%psb_z_base_multivect_type%axpby(m, alpha, x, beta, y, info)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_axpby_m_full_out

  subroutine z_cuda_mvect_axpbycz_vv(m, alpha, x, beta, y, gamma, z, idx_z, info)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m, idx_z
    complex(psb_dpk_), intent(in)                  :: alpha, beta, gamma
    class(psb_z_base_vect_type), intent(inout)   :: x, y
    class(psb_z_multivect_cuda), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_vect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()
            info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect, gamma, z%deviceVect, idx_z)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%axpby(m, alpha, x, beta, y, gamma, idx_z, info)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_axpbycz_vv

  subroutine z_cuda_mvect_axpbycz_mv(m, alpha, x, beta, y, idx_y, gamma, z, idx_z, info)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)                   :: m, idx_y, idx_z
    complex(psb_dpk_), intent(in)                      :: alpha, beta, gamma
    class(psb_z_base_vect_type), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()
            info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect, idx_y, gamma, z%deviceVect, idx_z)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%axpby(m, alpha, x, beta, y, idx_y, gamma, idx_z, info)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_axpbycz_mv

  subroutine z_cuda_mvect_axpbycz_mm_idxs(m, alpha, x, idx_x, beta, y, idx_y, z, gamma, idx_z, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m, idx_x, idx_y, idx_z
    complex(psb_dpk_), intent(in)                      :: alpha, beta, gamma
    class(psb_z_base_multivect_type), intent(inout) :: x, y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()
            info = axpbyMultiVecDevice(m, alpha, x%deviceVect, idx_x, beta, y%deviceVect, idx_y, gamma, z%deviceVect, idx_z)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%axpby(m, alpha, x, idx_x, beta, y, idx_y, gamma, idx_z, info)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_axpbycz_mm_idxs

  subroutine z_cuda_mvect_axpbycz_mm_full(m, alpha, x, beta, y, z, gamma, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta, gamma
    class(psb_z_base_multivect_type), intent(inout) :: x, y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()
            info = axpbyMultiVecDevice(m, alpha, x%deviceVect, beta, y%deviceVect, gamma, z%deviceVect)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%axpby(m, alpha, x, beta, y, gamma, info)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_axpbycz_mm_full

  subroutine z_cuda_mvect_axpbycz_mm_out(m, alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, w, idx_w, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m, idx_x, idx_y, idx_z, idx_w
    complex(psb_dpk_), intent(in)                      :: alpha, beta, gamma
    class(psb_z_base_multivect_type), intent(inout) :: x, y, z
    class(psb_z_multivect_cuda), intent(inout)      :: w
    integer(psb_ipk_), intent(out)                  :: info

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            select type(z)
              type is(psb_z_multivect_cuda)
                if(x%is_host()) call x%sync()
                if(y%is_host()) call y%sync()
                if(z%is_host()) call z%sync()
                if(w%is_host()) call w%sync()
                info = axpbyMultiVecDevice(m, alpha, x%deviceVect, idx_x, beta, y%deviceVect, idx_y, &
                                                      & gamma, z%deviceVect, idx_z, w%deviceVect, idx_w)
                if(info == psb_success_) call w%set_dev()

              class default
                goto 9999
            end select

          class default
            goto 9999
        end select

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    if(w%is_dev()) call w%sync()
    call w%psb_z_base_multivect_type%axpby(m, alpha, x, idx_x, beta, y, idx_y, gamma, z, idx_z, idx_w, info)
    if(info == psb_success_) call w%set_host()
  end subroutine z_cuda_mvect_axpbycz_mm_out

  subroutine z_cuda_mvect_colspan1D(m, x, coeff, y, info, upd_flag)
    use psi_serial_mod
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_z_multivect_cuda), intent(inout)  :: x
    complex(psb_dpk_), intent(in)                  :: coeff(:)
    class(psb_z_base_vect_type), intent(inout)  :: y 
    integer(psb_ipk_), intent(out)              :: info
    logical, intent(in)                         :: upd_flag

    logical(c_bool) :: upd_flag_c

    select type(y)
      type is(psb_z_vect_cuda)
        !WIP: not optimized
        if(x%is_host()) call x%sync()
        if((upd_flag) .and. (y%is_host())) call y%sync()
        upd_flag_c = upd_flag
        info = axpbyMultiVecDevice(m, x%deviceVect, coeff, y%deviceVect, upd_flag_c)
        if(info == psb_success_) call y%set_dev()
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call x%psb_z_base_multivect_type%axpby(m, coeff, y, info, upd_flag)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_colspan1D

  subroutine z_cuda_mvect_colspan2D(m, x, coeff, y, info, upd_flag)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    class(psb_z_multivect_cuda), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    complex(psb_dpk_), intent(in)                      :: coeff(:, :)
    integer(psb_ipk_), intent(out)                  :: info
    logical, intent(in)                             :: upd_flag

    logical(c_bool) :: upd_flag_c

    select type(y)
      type is(psb_z_multivect_cuda)
        !WIP: not optimized
        if(x%is_host()) call x%sync()
        if((upd_flag) .and. (y%is_host())) call y%sync()
        upd_flag_c = upd_flag
        info = axpbyMultiVecDevice(m, x%deviceVect, coeff, y%deviceVect, upd_flag_c)
        if(info == psb_success_) call y%set_dev()
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call x%psb_z_base_multivect_type%axpby(m, coeff, y, info, upd_flag)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_colspan2D

  subroutine z_cuda_mvect_dot_mm(m, x, y, res, info)
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    class(psb_z_multivect_cuda), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    complex(psb_dpk_), intent(out)                     :: res(:, :)
    integer(psb_ipk_), intent(out)                  :: info

    res = zzero
    select type(y)        
      type is (psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = dotMultiVecDevice(res, m, x%deviceVect, y%deviceVect)
        if(info /= psb_success_) then 
          info = psb_err_internal_error_
          call psb_errpush(info, 'z_cuda_multi_dot_mm')
        end if
  
      class default
        if(x%is_dev()) call x%sync()
        if(y%is_dev()) call y%sync()
        call x%psb_z_base_multivect_type%dotsbr(m, y, res, info)
    end select
  end subroutine z_cuda_mvect_dot_mm

  subroutine z_cuda_mvect_dot_mv(m, x, y, res, info)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_z_multivect_cuda), intent(inout)  :: x
    class(psb_z_base_vect_type), intent(inout)  :: y
    complex(psb_dpk_), intent(out)                 :: res(:)
    integer(psb_ipk_), intent(out)              :: info

    res = zzero
    select type(y)        
      type is (psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        info = dotMultiVecDevice(res, m, x%deviceVect, y%deviceVect)
        if(info /= psb_success_) then 
          info = psb_err_internal_error_
          call psb_errpush(info, 'z_cuda_multi_dot_mv')
        end if
  
      class default
        if(x%is_dev()) call x%sync()
        if(y%is_dev()) call y%sync()
        call x%psb_z_base_multivect_type%dotsbr(m, y, res, info)
    end select
  end subroutine z_cuda_mvect_dot_mv

  subroutine z_cuda_mvect_mlt_v_full(m, alpha, x, y, beta, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x
    class(psb_z_multivect_cuda), intent(inout)  :: y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()

        !Temp
        conjgx_ = .false.
        if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
        conjgy_ = .false.
        if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

        info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, conjgx_, conjgy_)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, beta, info, conjgx, conjgy)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_mlt_v_full

  subroutine z_cuda_mvect_mlt_v_idxs(m, alpha, x, y, idx_y, beta, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x
    class(psb_z_multivect_cuda), intent(inout)  :: y
    integer(psb_ipk_), intent(in)               :: idx_y
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()

        !Temp
        conjgx_ = .false.
        if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
        conjgy_ = .false.
        if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

        info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, idx_y, beta, conjgx_, conjgy_)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, idx_y, beta, info, conjgx, conjgy)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_mlt_v_idxs

  subroutine z_cuda_mvect_mlt_m_full(m, alpha, x, y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x
    class(psb_z_multivect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()

        !Temp
        conjgx_ = .false.
        if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
        conjgy_ = .false.
        if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

        info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, conjgx_, conjgy_)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, beta, info, conjgx, conjgy)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_mlt_m_full

  subroutine z_cuda_mvect_mlt_m_idxs(m, alpha, x, idx_x, y, idx_y, beta, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)                   :: idx_x, idx_y
    class(psb_z_multivect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()

        !Temp
        conjgx_ = .false.
        if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
        conjgy_ = .false.
        if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

        info = mltMultiVecDevice(m, alpha, x%deviceVect, idx_x, y%deviceVect, idx_y, beta, conjgx_, conjgy_)
        if(info == psb_success_) call y%set_dev()

      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, idx_x, idx_y, beta, info, conjgx, conjgy)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_mlt_m_idxs

  subroutine z_cuda_mvect_mlt_vv_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x, y
    class(psb_z_multivect_cuda), intent(inout)  :: z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_vect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, z%deviceVect, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, y, beta, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_vv_full_out

  subroutine z_cuda_mvect_mlt_vv_idxs_out(m, alpha, x, y, beta, z, idx_z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    complex(psb_dpk_), intent(in)                  :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)  :: x, y
    class(psb_z_multivect_cuda), intent(inout)  :: z
    integer(psb_ipk_), intent(in)               :: idx_z
    integer(psb_ipk_), intent(out)              :: info
    character(len=1), intent(in), optional  :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_vect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, z%deviceVect, idx_z, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, y, beta, idx_z, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_vv_idxs_out

  subroutine z_cuda_mvect_mlt_vm_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, z%deviceVect, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, y, beta, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_vm_full_out

  subroutine z_cuda_mvect_mlt_vm_idxs_out(m, alpha, x, y, idx_y, beta, z, idx_z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    integer(psb_ipk_), intent(in)                   :: idx_y, idx_z
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, idx_y, beta, z%deviceVect, idx_z, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, y, idx_y, beta, idx_z, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_vm_idxs_out

  subroutine z_cuda_mvect_mlt_mm_full_out(m, alpha, x, y, beta, z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x, y
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, beta, z%deviceVect, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, y, beta, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_mm_full_out

  subroutine z_cuda_mvect_mlt_mm_idxs_out(m, alpha, x, idx_x, y, idx_y, beta, z, idx_z, info, conjgx, conjgy)
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x, y
    integer(psb_ipk_), intent(in)                   :: idx_x, idx_y, idx_z
    class(psb_z_multivect_cuda), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(y)
          type is(psb_z_multivect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, idx_x, y%deviceVect, idx_y, &
                                        & beta, z%deviceVect, idx_z, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call z%psb_z_base_multivect_type%mlt(m, alpha, x, idx_x, y, idx_y, beta, idx_z, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_mm_idxs_out

  subroutine z_cuda_mvect_mlt_vm_ext(m, alpha, x, y, idx_y, beta, z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_vect_type), intent(inout)      :: x, z
    class(psb_z_multivect_cuda), intent(inout)      :: y
    integer(psb_ipk_), intent(in)                   :: idx_y
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_vect_cuda)
        select type(z)
          type is(psb_z_vect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, y%deviceVect, idx_y, beta, z%deviceVect, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, idx_y, beta, z, info, conjgx, conjgy)
    if(info == psb_success_) call y%set_host()
  end subroutine z_cuda_mvect_mlt_vm_ext

  subroutine z_cuda_mvect_mlt_mm_ext(m, alpha, x, idx_x, y, idx_y, beta, z, info, conjgx, conjgy)
    use psb_z_cuda_vect_mod, only : psb_z_vect_cuda
    implicit none
    integer(psb_ipk_), intent(in)                   :: m
    complex(psb_dpk_), intent(in)                      :: alpha, beta
    class(psb_z_base_multivect_type), intent(inout) :: x
    integer(psb_ipk_), intent(in)                   :: idx_x, idx_y
    class(psb_z_multivect_cuda), intent(inout)      :: y
    class(psb_z_base_vect_type), intent(inout)      :: z
    integer(psb_ipk_), intent(out)                  :: info
    character(len=1), intent(in), optional          :: conjgx, conjgy

    logical(c_bool) :: conjgx_, conjgy_

    select type(x)
      type is(psb_z_multivect_cuda)
        select type(z)
          type is(psb_z_vect_cuda)
            if(x%is_host()) call x%sync()
            if(y%is_host()) call y%sync()
            if(z%is_host()) call z%sync()

            !Temp
            conjgx_ = .false.
            if(present(conjgx)) conjgx_ = (psb_toupper(conjgx) == 'C')
            conjgy_ = .false.
            if(present(conjgy)) conjgy_ = (psb_toupper(conjgy) == 'C')

            info = mltMultiVecDevice(m, alpha, x%deviceVect, idx_x, y%deviceVect, idx_y, beta, z%deviceVect, conjgx_, conjgy_)
            if(info == psb_success_) call z%set_dev()

          class default
            goto 9999
        end select
      
      class default
        goto 9999
    end select
    return

  9999 continue
    if(x%is_dev()) call x%sync()
    if(y%is_dev()) call y%sync()
    if(z%is_dev()) call z%sync()
    call y%psb_z_base_multivect_type%mlt(m, alpha, x, idx_x, idx_y, beta, z, info, conjgx, conjgy)
    if(info == psb_success_) call z%set_host()
  end subroutine z_cuda_mvect_mlt_mm_ext

  function z_cuda_mvect_nrm2_full(m, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_z_multivect_cuda), intent(inout)  :: x
    real(psb_dpk_), allocatable :: res(:)

    integer(psb_ipk_) :: info
    ! WARNING: this should be changed.
    allocate(res(x%get_ncols()), stat = info)
    if(x%is_host()) call x%sync()
    info = nrm2MultiVecDeviceComplex(res, m, x%deviceVect)
  end function z_cuda_mvect_nrm2_full
  
  function z_cuda_mvect_nrm2_idxs(m, x, idx) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: m
    class(psb_z_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: idx
    real(psb_dpk_)  :: res
    
    integer(psb_ipk_) :: info
    ! WARNING: this should be changed.
    if(x%is_host()) call x%sync()
    info = nrm2MultiVecDeviceComplex(res, m, x%deviceVect, idx)
  end function z_cuda_mvect_nrm2_idxs

  subroutine z_cuda_mvect_scal(alpha, x)
    implicit none
    complex(psb_dpk_), intent(in)                  :: alpha
    class(psb_z_multivect_cuda), intent(inout)  :: x
    
    if(x%is_dev()) call x%sync()
    call x%psb_z_base_multivect_type%scal(alpha)
    call x%set_host()
  end subroutine z_cuda_mvect_scal
  
  function z_cuda_mvect_amax(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: n
    class(psb_z_multivect_cuda), intent(inout)  :: x
    real(psb_dpk_), allocatable :: res(:)
    
    if(x%is_dev()) call x%sync()
    res = x%psb_z_base_multivect_type%amax(n)
  end function z_cuda_mvect_amax

  function z_cuda_mvect_asum(n, x) result(res)
    implicit none
    integer(psb_ipk_), intent(in)               :: n
    class(psb_z_multivect_cuda), intent(inout)  :: x
    real(psb_dpk_), allocatable :: res(:)
    
    if(x%is_dev()) call x%sync()
    res = x%psb_z_base_multivect_type%asum(n)
  end function z_cuda_mvect_asum

  subroutine z_cuda_mvect_absval1(x)
    implicit none
    class(psb_z_multivect_cuda), intent(inout)  :: x

    if(x%is_host()) call x%sync()
    call x%psb_z_base_multivect_type%absval1()
    call x%set_host()
  end subroutine z_cuda_mvect_absval1

  subroutine z_cuda_mvect_absval2(x, y)
    implicit none
    class(psb_z_multivect_cuda), intent(inout)      :: x
    class(psb_z_base_multivect_type), intent(inout) :: y
    
    integer(psb_ipk_) :: info

    select type(y)
      class is (psb_z_multivect_cuda)
        if(x%is_host()) call x%sync()
        if(y%is_host()) call y%sync()
        call y%axpby(min(x%get_nrows(), y%get_nrows()), zone, x, zzero, info)
        call y%absval()

      class default
        if(x%is_dev()) call x%sync()
        call x%psb_z_base_multivect_type%absval2(y)
        call x%set_host()
    end select
  end subroutine z_cuda_mvect_absval2

  subroutine z_cuda_multi_vect_finalize(x)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    type(psb_z_multivect_cuda), intent(inout) :: x

    integer(psb_ipk_) :: info
    info = psb_success_

    call x%free_buffer(info)
    if(c_associated(x%deviceVect)) then 
      call freeMultiVecDevice(x%deviceVect)
      x%deviceVect = c_null_ptr
    end if

    if(allocated(x%buffer)) then 
      !!$ call inner_unregister(x%buffer)
      deallocate(x%buffer, stat = info)
    end if

    if(allocated(x%v)) deallocate(x%v, stat = info)
    call x%set_sync()
  end subroutine z_cuda_multi_vect_finalize
end module psb_z_cuda_multivect_mod
