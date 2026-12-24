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

module psb_i_cuda_vect_mod
  use iso_c_binding
  use psb_const_mod
  use psb_error_mod
  use psb_i_vect_mod
  use psb_cuda_env_mod
  use psb_i_vectordev_mod

  integer(psb_ipk_), parameter, private :: is_host = -1
  integer(psb_ipk_), parameter, private :: is_sync = 0 
  integer(psb_ipk_), parameter, private :: is_dev  = 1 
  
  type, extends(psb_i_base_vect_type) :: psb_i_vect_cuda
    integer                     :: state      = is_host
    type(c_ptr)                 :: deviceVect = c_null_ptr
    integer(c_int), allocatable :: pinned_buffer(:)
    type(c_ptr)                 :: dt_p_buf = c_null_ptr
    integer(c_int), allocatable :: buffer(:)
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
    procedure, pass(x) :: get_nrows => i_cuda_get_nrows
    procedure, nopass  :: get_fmt   => i_cuda_get_fmt
    procedure, pass(x) :: all      => i_cuda_all
    procedure, pass(x) :: zero     => i_cuda_zero
    procedure, pass(x) :: asb_m    => i_cuda_asb_m
    procedure, pass(x) :: sync     => i_cuda_sync
    procedure, pass(x) :: sync_space => i_cuda_sync_space
    procedure, pass(x) :: bld_x    => i_cuda_bld_x
    procedure, pass(x) :: bld_mn   => i_cuda_bld_mn
    procedure, pass(x) :: free     => i_cuda_free
    procedure, pass(x) :: ins_a    => i_cuda_ins_a
    procedure, pass(x) :: ins_v    => i_cuda_ins_v
    procedure, pass(x) :: is_host  => i_cuda_is_host
    procedure, pass(x) :: is_dev   => i_cuda_is_dev
    procedure, pass(x) :: is_sync  => i_cuda_is_sync
    procedure, pass(x) :: set_host => i_cuda_set_host
    procedure, pass(x) :: set_dev  => i_cuda_set_dev
    procedure, pass(x) :: set_sync => i_cuda_set_sync
    procedure, pass(x) :: set_scal => i_cuda_set_scal
    !!$ procedure, pass(x) :: set_vect => i_cuda_set_vect
    procedure, pass(x) :: gthzv_x  => i_cuda_gthzv_x
    procedure, pass(y) :: sctb     => i_cuda_sctb
    procedure, pass(y) :: sctb_x   => i_cuda_sctb_x
    procedure, pass(x) :: gthzbuf  => i_cuda_gthzbuf
    procedure, pass(y) :: sctb_buf => i_cuda_sctb_buf
    procedure, pass(x) :: new_buffer   => i_cuda_new_buffer
    procedure, nopass  :: device_wait  => i_cuda_device_wait
    procedure, pass(x) :: free_buffer  => i_cuda_free_buffer
    procedure, pass(x) :: maybe_free_buffer  => i_cuda_maybe_free_buffer
    procedure, pass(x) :: check_addr  => i_cuda_check_addr
    procedure, pass(x) :: dev_comm          => i_cuda_dev_comm
    procedure, pass(x) :: comm_buf_ptr      => i_cuda_comm_buf_ptr
    procedure, pass(x) :: comm_buf_copy     => i_cuda_comm_buf_copy
    procedure, pass(x) :: dev_comm_reserve  => i_cuda_dev_comm_reserve

    final              :: i_cuda_vect_finalize
  end type psb_i_vect_cuda

  public  :: psb_i_vect_cuda_
  private :: constructor
  interface psb_i_vect_cuda_
    module procedure constructor
  end interface psb_i_vect_cuda_

contains
  function constructor(x) result(this)
    integer(psb_ipk_)        :: x(:)
    type(psb_i_vect_cuda) :: this

    integer(psb_ipk_) :: info

    this%v = x
    call this%asb(size(x), info)
  end function constructor
    
  subroutine i_cuda_device_wait()
    call psb_cudaSync()
  end subroutine i_cuda_device_wait

  subroutine i_cuda_new_buffer(n, x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: n
    class(psb_i_vect_cuda), intent(inout) :: x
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
    ! i_cuda_dtbuf_need, only on the paths that use it: not needed with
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

    call i_cuda_comm_buf_acquire(x, n)
  end subroutine i_cuda_new_buffer

  !
  ! Register (pin) COMBUF for the UVA host-buffer exchange, once per
  ! allocation of COMBUF; DT_C_BUF is its device alias.
  !
  subroutine i_cuda_combuf_pin(x, info)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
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
  end subroutine i_cuda_combuf_pin

  !
  ! DT_BUF large enough to stage the whole COMBUF (offsets as in COMBUF);
  ! the previous exchange is complete (device_wait), so it can be replaced.
  !
  subroutine i_cuda_dtbuf_need(x, info)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer, intent(out)                  :: info

    integer :: n
    info = psb_success_
    n = 0
    if(allocated(x%combuf)) n = size(x%combuf)
    if(c_associated(x%dt_buf) .and. (x%dt_buf_sz >= n)) return
    if(c_associated(x%dt_buf)) call freeInt(x%dt_buf)
    x%dt_buf    = c_null_ptr
    x%dt_buf_sz = 0
    info = allocateInt(x%dt_buf,max(n, 1))
    if(info == psb_success_) x%dt_buf_sz = max(n, 1)
  end subroutine i_cuda_dtbuf_need

  subroutine i_cuda_maybe_free_buffer(x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    call i_cuda_comm_buf_release(x)
    if(psb_cuda_get_maybe_free_buffer()) call x%free_buffer(info)
  end subroutine i_cuda_maybe_free_buffer

  subroutine i_cuda_free_buffer(x, info)
    use psb_realloc_mod
    use psb_cuda_env_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    call i_cuda_comm_buf_release(x)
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
      call freeInt(x%dt_buf)
      x%dt_buf  = c_null_ptr
    end if

    if(c_associated(x%i_buf)) then 
      call freeInt(x%i_buf)
      x%i_buf = c_null_ptr
    end if

    x%dt_buf_sz = 0
    x%i_buf_sz = 0
  end subroutine i_cuda_free_buffer

  subroutine i_cuda_check_addr(x)
    class(psb_i_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) info;
    select type(ii => x) 
      class is (psb_i_vect_cuda) 
        info = checkMultiVecDeviceInt(x%deviceVect)
      class default
        write(0, *) 'Check addr: cuda version, why am I here? '
    end select
  end subroutine i_cuda_check_addr

  subroutine i_cuda_gthzv_x(i, n, idx, x, y)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_i_vect_cuda)      :: x
    integer(psb_ipk_)              :: y(:)
    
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

          info = igathMultiVecDeviceIntVecIdx(x%deviceVect, 0, n, i, &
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
              call freeInt(x%dt_buf)
              x%dt_buf = c_null_ptr
            end if
            info = allocateInt(x%dt_buf, n)
            x%dt_buf_sz = n
          end if
          if(info == psb_success_) info = igathMultiVecDeviceIntVecIdx(x%deviceVect, &
                                                  & 0, n, i, ii%deviceVect, 1, x%dt_buf, 1)
          if(info == psb_success_) info = readInt(x%dt_buf, y, n)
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
            call freeInt(x%dt_buf)
            x%dt_buf = c_null_ptr
          end if
          info = allocateInt(x%dt_buf, n)
          x%dt_buf_sz = n
        end if

        if(info == psb_success_) info = writeInt(x%i_buf, ii%v, ni)
        if(info == psb_success_) info = igathMultiVecDeviceInt(x%deviceVect, &
                                            & 0, n, i, x%i_buf, 1, x%dt_buf, 1)
        if(info == psb_success_) info = readInt(x%dt_buf, y, n)
    end select
  end subroutine i_cuda_gthzv_x

  subroutine i_cuda_gthzbuf(i, n, idx, x)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_i_vect_cuda)      :: x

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
          info = igathMultiVecDeviceIntVecIdx(x%deviceVect, 0, n, i, &
                                                & ii%deviceVect, i, x%dc_buf, 1)
        else if(psb_cuda_DeviceHasUVA()) then 
          call i_cuda_combuf_pin(x,info)
          if(info == psb_success_) info = igathMultiVecDeviceIntVecIdx(x%deviceVect, 0, n, i, &
                                                                        & ii%deviceVect, i, x%dt_c_buf, 1)
        else
          call i_cuda_dtbuf_need(x,info)
          if(info == psb_success_) info = igathMultiVecDeviceIntVecIdx(x%deviceVect, 0, n, i, &
                                                                        & ii%deviceVect, i, x%dt_buf, 1)
          if(info == psb_success_) info = readInt(i, x%dt_buf, x%combuf(i:), n, 1)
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
            info = igathMultiVecDeviceInt(x%deviceVect, 0, n, i, &
                                            & x%i_buf, i,x%dc_buf, 1)
          else
            call i_cuda_dtbuf_need(x, info)
            if(info == psb_success_) info = igathMultiVecDeviceInt(x%deviceVect, 0, n, i, &
                                                                    & x%i_buf, i, x%dt_buf, 1)
            if(info == psb_success_) info = readInt(i, x%dt_buf, x%combuf(i:), n, 1)
          end if
        end if
    end select
  end subroutine i_cuda_gthzbuf

  !
  !> \brief Take the device buffer of the process for the halo exchange
  !!        prepared by new_buffer. It is taken only with CUDA-aware MPI and
  !!        when no other vector is using it, otherwise the exchange goes
  !!        through the host COMBUF. The buffer has the same layout as COMBUF
  !!        and is released by maybe_free_buffer.
  !! \param x  vector of the exchange
  !! \param n  number of entries sent and received by the exchange
  !
  subroutine i_cuda_comm_buf_acquire(x, n)
    use psb_cuda_env_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: n

    call i_cuda_comm_buf_release(x)
    if(.not. psb_cuda_get_dev_comm()) return
    x%dc_on = psb_cuda_comm_buf_acquire(int(max(n,1), c_size_t) * int(psb_sizeof_ip, c_size_t), x%dc_buf)
  end subroutine i_cuda_comm_buf_acquire

  !
  !> \brief Give back the device buffer of the process, if this vector has it.
  !! \param x  vector of the exchange
  !
  subroutine i_cuda_comm_buf_release(x)
    use psb_cuda_env_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x

    if(x%dc_on) call psb_cuda_comm_buf_release()
    x%dc_on  = .false.
    x%dc_buf = c_null_ptr
  end subroutine i_cuda_comm_buf_release

  subroutine i_cuda_dev_comm_reserve(x, n, buffer_is_new)
    use psb_cuda_env_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: n
    integer(psb_ipk_), intent(out)        :: buffer_is_new

    ! Same size requested later by the exchange itself (new_buffer)
    call psb_cuda_comm_buf_reserve(int(max(n,1), c_size_t) * int(psb_sizeof_ip, c_size_t), buffer_is_new)
  end subroutine i_cuda_dev_comm_reserve

  function i_cuda_dev_comm(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in) :: x
    logical :: res
    res = x%dc_on
  end function i_cuda_dev_comm

  ! Device buffer while held (new_buffer/maybe_free_buffer), else host COMBUF
  function i_cuda_comm_buf_ptr(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in), target :: x
    type(c_ptr) :: res

    if(x%dc_on) then
      res = x%dc_buf
    else
      res = c_null_ptr
      if(allocated(x%combuf)) then
        if(size(x%combuf) > 0) res = c_loc(x%combuf)
      end if
    end if
  end function i_cuda_comm_buf_ptr

  subroutine i_cuda_comm_buf_copy(x, dst, src, n)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)         :: dst, src, n

    integer(psb_ipk_) :: info
    if(n <= 0) return
    if(x%dev_comm()) then
      info = copyDeviceRange(x%dc_buf, dst, src, n, int(psb_sizeof_ip, c_int))
      if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, &
                                                & 'i_cuda_comm_buf_copy')
    else
      x%combuf(dst : dst+n-1) = x%combuf(src : src+n-1)
    end if
  end subroutine i_cuda_comm_buf_copy

  subroutine i_cuda_sctb(n, idx, x, beta, y)
    implicit none
    !use psb_const_mod
    integer(psb_mpk_)       :: n
    integer(psb_ipk_)       :: idx(:)
    integer(psb_ipk_)          :: x(:), beta
    class(psb_i_vect_cuda)  :: y

    integer(psb_ipk_)     :: info

    if(n == 0) return

    if(y%is_dev()) call y%sync()

    call y%psb_i_base_vect_type%sctb(n, idx, x, beta)
    call y%set_host()
  end subroutine i_cuda_sctb

  subroutine i_cuda_sctb_x(i, n, idx, x, beta, y)
    use psb_cuda_env_mod
    use psi_serial_mod
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    integer(psb_ipk_)              :: x(:), beta
    class(psb_i_vect_cuda)      :: y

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
          info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, 0, n, i, &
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
              call freeInt(y%dt_buf)
              y%dt_buf = c_null_ptr
            end if
            info = allocateInt(y%dt_buf, n)
            y%dt_buf_sz = n
          end if
          info = writeInt(y%dt_buf, x, n)
          info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, 0, n, i, &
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
            call freeInt(y%dt_buf)
            y%dt_buf = c_null_ptr
          end if
          info = allocateInt(y%dt_buf, n)
          y%dt_buf_sz = n
        end if

        if(info == psb_success_) info = writeInt(y%i_buf, ii%v(i:i+n-1), n)
        info = writeInt(y%dt_buf, x, n)
        info = iscatMultiVecDeviceInt(y%deviceVect, 0, n, 1, &
                                  & y%i_buf, 1, y%dt_buf, 1, beta)
    end select

    !
    !  Need a sync here to make sure we are not reallocating
    !  the buffers before iscatMulti has finished.
    !
    call psb_cudaSync()       
    call y%set_dev()
  end subroutine i_cuda_sctb_x

  subroutine i_cuda_sctb_buf(i, n, idx, beta, y)
    use psi_serial_mod
    use psb_cuda_env_mod
    implicit none
    integer(psb_ipk_)           :: i
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    integer(psb_ipk_)              :: beta
    class(psb_i_vect_cuda)      :: y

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
          info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, 0, n, i, &
                                  & ii%deviceVect, i, y%dc_buf, 1, beta)
        else if(psb_cuda_DeviceHasUVA()) then 
          call i_cuda_combuf_pin(y, info)
          if(info == psb_success_) info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, 0, n, i, &
                                                          & ii%deviceVect, i, y%dt_c_buf, 1, beta)
        else 
          call i_cuda_dtbuf_need(y,info)
          if(info == psb_success_) info = writeInt(i, y%dt_buf, y%combuf(i:), n, 1)
          if(info == psb_success_) info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, 0, n, i, &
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
            info = iscatMultiVecDeviceInt(y%deviceVect, 0, n, i, &
                                    & y%i_buf, i, y%dc_buf, 1, beta)
          else
            call i_cuda_dtbuf_need(y,info)
            if(info == psb_success_) info = writeInt(i, y%dt_buf, y%combuf(i:), n, 1)
            if(info == psb_success_) info = iscatMultiVecDeviceInt(y%deviceVect, &
                                            & 0, n, i, y%i_buf, i, y%dt_buf, 1, beta)
          end if
        end if
    end select
    ! The scatter wrote on the device: the device copy is now the valid one
    ! (without this a vector that was in sync state kept a stale host copy)
    call y%set_dev()
    !!$  write(0, *) 'Done sctb_buf'
  end subroutine i_cuda_sctb_buf

  subroutine i_cuda_bld_x(x, this, scratch)
    use psb_base_mod
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)            :: this(:)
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
      call psb_errpush(info, 'i_cuda_bld_x', i_err = (/size(this), izero, izero, izero, izero/))
    end if

    x%v(:) = this(:) 
    call x%set_host()
    call x%sync()
  end subroutine i_cuda_bld_x

  subroutine i_cuda_bld_mn(x, n, scratch)
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_mpk_), intent(in)         :: n
    logical, intent(in), optional :: scratch

    logical :: scratch_
    integer(psb_ipk_) :: info

    if(present(scratch)) then
      scratch_ = scratch
    else
      scratch_ = .false.
    end if

    call x%all(n, info)
    if(info /= psb_success_)call psb_errpush(info, 'i_cuda_bld_n', i_err=(/n, n, n, n, n/))
  end subroutine i_cuda_bld_mn

  subroutine i_cuda_set_host(x)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    
    x%state = is_host
  end subroutine i_cuda_set_host

  subroutine i_cuda_set_dev(x)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    
    x%state = is_dev
  end subroutine i_cuda_set_dev

  subroutine i_cuda_set_sync(x)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    
    x%state = is_sync
  end subroutine i_cuda_set_sync

  function i_cuda_is_dev(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in) :: x
    logical :: res
  
    res = (x%state == is_dev)
  end function i_cuda_is_dev
  
  function i_cuda_is_host(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_host)
  end function i_cuda_is_host

  function i_cuda_is_sync(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_sync)
  end function i_cuda_is_sync

  function i_cuda_get_nrows(x) result(res)
    implicit none
    class(psb_i_vect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = izero
    if(allocated(x%v)) res = size(x%v)
  end function i_cuda_get_nrows

  function i_cuda_get_fmt() result(res)
    implicit none
    character(len=5)  :: res
    res = 'iGPU'
  end function i_cuda_get_fmt
  
  subroutine i_cuda_all(n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)       :: n
    class(psb_i_vect_cuda), intent(out) :: x
    integer(psb_ipk_), intent(out)      :: info
    
    call psb_realloc(n, x%v, info)
    if(info == psb_success_) call x%set_host()
    if(info == psb_success_) call x%sync_space(info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'i_cuda_all', i_err = (/n, n, n, n, n/))
    end if
  end subroutine i_cuda_all

  subroutine i_cuda_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    ! Since we are overwriting, make sure to do it on the GPU side
    call x%set_dev()
    call x%set_scal(izero)
  end subroutine i_cuda_zero

  subroutine i_cuda_asb_m(n, x, info, scratch)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_mpk_), intent(in)         :: n
    class(psb_i_vect_cuda), intent(inout) :: x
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
        call x%psb_i_base_vect_type%asb(n, info, scratch = scratch_)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()
      end if
    else
      if(x%get_nrows() < n) then 
        call x%psb_i_base_vect_type%asb(n, info, scratch = scratch_)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()      
      end if
    end if
  end subroutine i_cuda_asb_m

  subroutine i_cuda_sync_space(x, info)
    use psb_base_mod, only : psb_realloc
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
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
        info = FallocMultiVecDevice(x%deviceVect, 1, nh, spgpu_type_int)
        if(info == spgpu_outofmem) info = psb_err_alloc_request_
      end if
    end if
  end subroutine i_cuda_sync_space

  subroutine i_cuda_sync(x)
    use psb_base_mod, only : psb_realloc
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x

    integer(psb_ipk_) :: n, info   
    info = psb_success_

    if(x%is_host()) then 
      if(.not. c_associated(x%deviceVect)) then 
        n    = size(x%v)
        info = FallocMultiVecDevice(x%deviceVect, 1, n, spgpu_type_int)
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
      call psb_errpush(info, 'i_cuda_sync')
    end if
  end subroutine i_cuda_sync

  subroutine i_cuda_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info
    
    info = psb_success_
    if(allocated(x%v)) deallocate(x%v, stat = info)
    if(c_associated(x%deviceVect)) then
      !!$ write(0, *)'i_cuda_free Calling freeMultiVecDevice'
      call freeMultiVecDevice(x%deviceVect)
      x%deviceVect=c_null_ptr
    end if
    call x%free_buffer(info)
    call x%set_sync()
  end subroutine i_cuda_free

  subroutine i_cuda_set_scal(x, val, first, last)
    implicit none
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(in)            :: val
    integer(psb_ipk_), optional :: first, last
    
    integer(psb_ipk_) :: info, first_, last_
    first_ = 1
    last_  = x%get_nrows()
    if(present(first)) first_ = max(1, first)
    if(present(last))  last_  = min(last, last_)
    
    info = setScalDevice(val, first_, last_, 1, x%deviceVect)
    call x%set_dev()
  end subroutine i_cuda_set_scal


  subroutine i_cuda_vect_finalize(x)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    type(psb_i_vect_cuda), intent(inout)  :: x

    integer(psb_ipk_) :: info
    
    info = psb_success_
    call x%free(info)
  end subroutine i_cuda_vect_finalize

  subroutine i_cuda_ins_v(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: n, dupl, maxr
    class(psb_i_base_vect_type), intent(inout)  :: irl
    class(psb_i_base_vect_type), intent(inout)  :: val
    class(psb_i_vect_cuda), intent(inout)       :: x
    integer(psb_ipk_), intent(out)              :: info

    integer(psb_ipk_) :: i, isz
    logical :: done_cuda

    info = psb_success_
    if(psb_errstatus_fatal()) return 

    done_cuda = .false. 
    select type(virl => irl)
      class is (psb_i_vect_cuda) 
        select type(vval => val)
          class is (psb_i_vect_cuda) 
            if(vval%is_host()) call vval%sync()
            if(virl%is_host()) call virl%sync()
            if(x%is_host())    call x%sync()
            info = geinsMultiVecDeviceInt(n, virl%deviceVect, &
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
  end subroutine i_cuda_ins_v
  
  subroutine i_cuda_ins_a(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)         :: n, dupl, maxr
    integer(psb_ipk_), intent(in)         :: irl(:)
    integer(psb_ipk_), intent(in)            :: val(:)
    class(psb_i_vect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)        :: info

    info = psb_success_
    if(x%is_dev()) call x%sync()
    call x%psb_i_base_vect_type%ins(n, irl, val, dupl, maxr, info)
    call x%set_host()
  end subroutine i_cuda_ins_a
end module psb_i_cuda_vect_mod

!
! Multivectors
! 
module psb_i_cuda_multivect_mod
  use iso_c_binding
  use psb_const_mod
  use psb_error_mod
  use psb_i_multivect_mod
  use psb_i_base_multivect_mod
  use psb_cuda_env_mod
  use psb_i_vect_mod
  use psb_i_cuda_vect_mod
  use psb_i_vectordev_mod

  integer(psb_ipk_), parameter, private :: is_host = -1
  integer(psb_ipk_), parameter, private :: is_sync = 0 
  integer(psb_ipk_), parameter, private :: is_dev  = 1 

  
  type, extends(psb_i_base_multivect_type) :: psb_i_multivect_cuda
    integer(psb_ipk_)           :: state = is_host, m_nrows = 0, m_ncols = 0
    type(c_ptr)                 :: deviceVect = c_null_ptr
    integer(c_int), allocatable :: buffer(:, :)
    type(c_ptr)                 :: dt_buf = c_null_ptr
    ! Halo exchange buffers: device copy of COMBUF (no UVA), mapped pointer to
    ! the registered COMBUF (UVA) and device copy of the index list.
    integer                     :: dt_buf_sz = 0
    type(c_ptr)                 :: dt_p_buf = c_null_ptr
    type(c_ptr)                 :: i_buf = c_null_ptr
    integer                     :: i_buf_sz = 0
  contains
    !
    !  Constructors/allocators
    !
    procedure, pass(x) :: bld_x => i_cuda_multi_bld_x
    procedure, pass(x) :: bld_n => i_cuda_multi_bld_n
    procedure, pass(x) :: all   => i_cuda_multi_all

    !
    ! Insert/set, assembly and free.
    !
    procedure, pass(x) :: ins   => i_cuda_multi_ins
    procedure, pass(x) :: zero  => i_cuda_multi_zero
    procedure, pass(x) :: asb   => i_cuda_multi_asb
    procedure, pass(x) :: free  => i_cuda_multi_free

    !
    ! Basic info
    !
    procedure, pass(x) :: get_nrows => i_cuda_multi_get_nrows
    procedure, pass(x) :: get_ncols => i_cuda_multi_get_ncols
    procedure, nopass  :: get_fmt   => i_cuda_multi_get_fmt

    !
    ! Sync: centerpiece of handling of external storage.
    !
    procedure, pass(x) :: sync        => i_cuda_multi_sync
    procedure, pass(x) :: sync_space  => i_cuda_multi_sync_space
    procedure, pass(x) :: is_host     => i_cuda_multi_is_host
    procedure, pass(x) :: is_dev      => i_cuda_multi_is_dev
    procedure, pass(x) :: is_sync     => i_cuda_multi_is_sync
    procedure, pass(x) :: set_host    => i_cuda_multi_set_host
    procedure, pass(x) :: set_dev     => i_cuda_multi_set_dev
    procedure, pass(x) :: set_sync    => i_cuda_multi_set_sync

    !
    ! Set/get data from/to an external array
    !
    procedure, pass(x) :: set_scal  => i_cuda_multi_set_scal
    procedure, pass(x) :: set_vect  => i_cuda_multi_set_vect

    !!$ procedure, pass(x) :: gthzv_x  => i_cuda_multi_gthzv_x
    !!$ procedure, pass(y) :: sctb     => i_cuda_multi_sctb
    !!$ procedure, pass(y) :: sctb_x   => i_cuda_multi_sctb_x

    !
    ! Halo exchange
    !
    procedure, pass(x) :: new_buffer        => i_cuda_multi_new_buffer
    procedure, nopass  :: device_wait       => i_cuda_multi_device_wait
    procedure, pass(x) :: free_buffer       => i_cuda_multi_free_buffer
    procedure, pass(x) :: maybe_free_buffer => i_cuda_multi_maybe_free_buffer
    procedure, pass(x) :: gthzbuf           => i_cuda_multi_gthzbuf
    procedure, pass(x) :: gthzbuf_col       => i_cuda_multi_gthzbuf_col
    procedure, pass(y) :: sctb_buf          => i_cuda_multi_sctb_buf
    procedure, pass(y) :: sctb_buf_col      => i_cuda_multi_sctb_buf_col
    final :: i_cuda_multi_vect_finalize
  end type psb_i_multivect_cuda

  public  :: psb_i_multivect_cuda
  private :: mconstructor
  interface psb_i_multivect_cuda
    module procedure mconstructor
  end interface

contains
  function mconstructor(x) result(this)
    integer(psb_ipk_)  :: x(:, :)
    type(psb_i_multivect_cuda)  :: this

    integer(psb_ipk_) :: info

    this%v = x
    call this%asb(size(x, 1), size(x, 2), info)
  end function mconstructor
    
  !!$  subroutine i_cuda_multi_gthzv_x(i, n, idx, x, y)
  !!$    use psi_serial_mod
  !!$    integer(psb_ipk_) :: i, n
  !!$    class(psb_i_base_multivect_type) :: idx
  !!$    integer(psb_ipk_) ::  y(:)
  !!$    class(psb_i_multivect_cuda) :: x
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
  !!$      info = igathMultiVecDeviceInt(x%deviceVect, &
  !!$           & 0, i, n, ii%deviceVect, x%dt_buf, 1)
  !!$      call psb_cudaSync()
  !!$      y(1:n) = x%buffer(1:n)
  !!$      
  !!$    class default
  !!$      call x%gth(n, ii%v(i:), y)
  !!$    end select
  !!$  end subroutine i_cuda_multi_gthzv_x

  !!$  subroutine i_cuda_multi_sctb(n, idx, x, beta, y)
  !!$    implicit none
  !!$    !use psb_const_mod
  !!$    integer(psb_ipk_)     :: n, idx(:)
  !!$    integer(psb_ipk_)        :: beta, x(:)
  !!$    class(psb_i_multivect_cuda) :: y
  !!$    integer(psb_ipk_)     :: info
  !!$
  !!$    if(n == 0) return
  !!$    
  !!$    if(y%is_dev())  call y%sync()
  !!$          
  !!$    call y%psb_i_base_multivect_type%sctb(n, idx, x, beta)
  !!$    call y%set_host()
  !!$  end subroutine i_cuda_multi_sctb

  !!$  subroutine i_cuda_multi_sctb_x(i, n, idx, x, beta, y)
  !!$    use psi_serial_mod
  !!$    integer(psb_ipk_) :: i, n
  !!$    class(psb_i_base_multivect_type) :: idx
  !!$    integer(psb_ipk_) :: beta, x(:)
  !!$    class(psb_i_multivect_cuda) :: y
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
  !!$      info = iscatMultiVecDeviceInt(y%deviceVect, &
  !!$           & 0, i, n, ii%deviceVect, y%dt_buf, 1, beta)
  !!$
  !!$      call y%set_dev()
  !!$      call psb_cudaSync()   
  !!$      
  !!$    class default
  !!$      call y%sct(n, ii%v(i:), x, beta)
  !!$    end select
  !!$  end subroutine i_cuda_multi_sctb_x

  subroutine i_cuda_multi_bld_x(x, this)
    use psb_base_mod
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)                  :: this(:, :)

    integer(psb_ipk_) :: info, m, n
    m = size(this, 1)
    n = size(this, 2)
    x%m_nrows = m
    x%m_ncols = n
    call psb_realloc(m, n, x%v, info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'i_cuda_multi_bld_x', &
           & i_err = (/size(this, 1), size(this, 2), izero, izero, izero, izero/))
    end if
    x%v(1 : m, 1 : n)  = this(1 : m, 1 : n) 
    call x%set_host()
    call x%sync()
  end subroutine i_cuda_multi_bld_x

  subroutine i_cuda_multi_bld_n(x, m, n, scratch)
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)               :: m, n
    logical, intent(in), optional :: scratch

    integer(psb_ipk_) :: info
    call x%all(m, n, info)
    call x%asb(m, n, info, scratch = scratch)
    if(info /= psb_success_) call psb_errpush(info, 'i_cuda_multi_bld_n', i_err = (/m, n, n, n, n/))
  end subroutine i_cuda_multi_bld_n
  
  subroutine i_cuda_multi_all(m, n, x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)             :: m, n
    class(psb_i_multivect_cuda), intent(out)  :: x
    integer(psb_ipk_), intent(out)            :: info
    
    call psb_realloc(m, n, x%v, info, pad = izero)
    x%m_nrows = m
    x%m_ncols = n
    if(info == psb_success_) call x%set_host()
    if(info == psb_success_) call x%sync_space(info)
    if(info /= psb_success_) then 
      info = psb_err_alloc_request_
      call psb_errpush(info, 'i_cuda_multi_all', i_err = (/m, n, n, n, n/))
    end if
  end subroutine i_cuda_multi_all

  subroutine i_cuda_multi_ins(n, irl, val, dupl, x, maxr, info)
    use psi_serial_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: n, dupl, maxr
    integer(psb_ipk_), intent(in)               :: irl(:)
    integer(psb_ipk_), intent(in)                  :: val(:, :)
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info

    info = psb_success_
    if(x%is_dev()) call x%sync()
    call x%psb_i_base_multivect_type%ins(n, irl, val, dupl, maxr, info)
    call x%set_host()
  end subroutine i_cuda_multi_ins

  subroutine i_cuda_multi_zero(x)
    use psi_serial_mod
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    
    if(allocated(x%v)) x%v = izero
    call x%set_host()
  end subroutine i_cuda_multi_zero

  subroutine i_cuda_multi_asb(m, n, x, info, scratch)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)               :: m, n
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(out)              :: info
    logical, intent(in), optional               :: scratch

    integer(psb_ipk_) :: nd, nc

    info = psb_success_
    x%m_nrows = m
    x%m_ncols = n
    if(x%is_host()) then 
      call x%psb_i_base_multivect_type%asb(m, n, info, scratch)
      if(info == psb_success_) call x%sync_space(info)
    else if(x%is_dev()) then 
      nd = getMultiVecDevicePitch(x%deviceVect)
      nc = getMultiVecDeviceCount(x%deviceVect)
      if((nd < m) .or. (nc < n)) then 
        call x%sync()
        call x%psb_i_base_multivect_type%asb(m, n, info)      
        if(info == psb_success_) call x%sync_space(info)
        call x%set_host()
      end if
    end if
  end subroutine i_cuda_multi_asb

  subroutine i_cuda_multi_device_wait()
    call psb_cudaSync()
  end subroutine i_cuda_multi_device_wait

  !
  ! Communication buffer. COMBUF holds N*NCOLS entries; with UVA it stays
  ! registered between exchanges, because pinning is expensive and the device
  ! may be reading it until device_wait. Registered memory must not move, so it
  ! is released and registered again only when it has to grow.
  !
  subroutine i_cuda_multi_new_buffer(n, x, info)
    use psb_realloc_mod
    implicit none
    integer(psb_ipk_), intent(in)              :: n
    class(psb_i_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    integer(psb_ipk_) :: nb

    info = psb_success_
    nb   = n * x%get_ncols()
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
        call freeInt(x%dt_buf)
        x%dt_buf    = c_null_ptr
        x%dt_buf_sz = 0
      end if
      if((info == psb_success_) .and. (.not. c_associated(x%dt_buf))) then
        info = allocateInt(x%dt_buf, nb)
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
    if(info /= psb_success_) call psb_errpush(psb_err_alloc_dealloc_, 'i_cuda_multi_new_buffer')
  end subroutine i_cuda_multi_new_buffer

  subroutine i_cuda_multi_maybe_free_buffer(x, info)
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    info = psb_success_
    if(psb_cuda_get_maybe_free_buffer()) call x%free_buffer(info)
  end subroutine i_cuda_multi_maybe_free_buffer

  subroutine i_cuda_multi_free_buffer(x, info)
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    integer(psb_ipk_), intent(out)             :: info

    info = psb_success_
    if(allocated(x%combuf)) then
      if(c_associated(x%dt_p_buf)) call inner_unregister(x%combuf)
      deallocate(x%combuf, stat = info)
    end if
    x%dt_p_buf = c_null_ptr
    if(c_associated(x%dt_buf)) call freeInt(x%dt_buf)
    x%dt_buf    = c_null_ptr
    x%dt_buf_sz = 0
    if(c_associated(x%i_buf)) call freeInt(x%i_buf)
    x%i_buf    = c_null_ptr
    x%i_buf_sz = 0
  end subroutine i_cuda_multi_free_buffer

  !
  ! Gather one column from the device into COMBUF(IXB:IXB+N-1); the indices are
  ! IDX(I:I+N-1). With UVA the data is complete only after device_wait.
  !
  subroutine i_cuda_multi_dev_gth(i, ixb, n, idx, col, x)
    implicit none
    integer(psb_ipk_), intent(in) :: i, ixb, col
    integer(psb_mpk_), intent(in) :: n
    class(psb_i_base_vect_type)   :: idx
    class(psb_i_multivect_cuda)   :: x

    type(c_ptr) :: hbuf
    logical     :: uva
    integer     :: info

    if(n <= 0) return
    info = psb_success_
    uva  = psb_cuda_DeviceHasUVA()
    hbuf = x%dt_buf
    if(uva) hbuf = x%dt_p_buf
    select type(ii => idx)
      class is (psb_i_vect_cuda)
        if(ii%is_host()) call ii%sync()
        info = igathMultiVecDeviceIntVecIdx(x%deviceVect, col - 1, n, i, ii%deviceVect, ixb, hbuf, 1)
        
      class default
        info = writeInt(i, x%i_buf, ii%v(i:), n, 1)
        if(info == psb_success_) info = igathMultiVecDeviceInt(x%deviceVect, col - 1, n, i, x%i_buf, ixb, hbuf, 1)
    end select
    if((info == psb_success_) .and. (.not. uva)) info = readInt(ixb, x%dt_buf, x%combuf(ixb:), n, 1)
    if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'i_cuda_multi_dev_gth')
  end subroutine i_cuda_multi_dev_gth

  !
  ! Scatter COMBUF(IYB:IYB+N-1) into one column on the device.
  !
  subroutine i_cuda_multi_dev_sct(i, iyb, n, idx, col, beta, y)
    implicit none
    integer(psb_ipk_), intent(in) :: i, iyb, col
    integer(psb_mpk_), intent(in) :: n
    class(psb_i_base_vect_type)   :: idx
    integer(psb_ipk_), intent(in)    :: beta
    class(psb_i_multivect_cuda)   :: y

    type(c_ptr) :: hbuf
    integer     :: info

    if(n <= 0) return
    info = psb_success_
    if(psb_cuda_DeviceHasUVA()) then
      hbuf = y%dt_p_buf
    else
      hbuf = y%dt_buf
      info = writeInt(iyb, y%dt_buf, y%combuf(iyb:), n, 1)
    end if
    if(info == psb_success_) then
      ! The interface names the third and fourth arguments FIRST and N, the C
      ! routine takes N and FIRST: they are passed by position, as elsewhere.
      select type(ii => idx)
        class is (psb_i_vect_cuda)
          if(ii%is_host()) call ii%sync()
          info = iscatMultiVecDeviceIntVecIdx(y%deviceVect, col - 1, n, i, ii%deviceVect, iyb, hbuf, 1, beta)
        class default
          info = writeInt(i, y%i_buf, ii%v(i:), n, 1)
          if(info == psb_success_) info = iscatMultiVecDeviceInt(y%deviceVect, col - 1, n, i, y%i_buf, iyb, hbuf, 1, beta)
      end select
    end if
    if(info /= psb_success_) call psb_errpush(psb_err_internal_error_, 'i_cuda_multi_dev_sct')
  end subroutine i_cuda_multi_dev_sct

  !
  ! Gather: use the device only when it holds the valid copy; the host path
  ! avoids moving the whole multivector just to read a few entries.
  !
  subroutine i_cuda_multi_gthzbuf(i, ixb, n, idx, x)
    implicit none
    integer(psb_ipk_)           :: i, ixb
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_i_multivect_cuda) :: x
    integer(psb_ipk_) :: j

    if(.not. allocated(x%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'gthzbuf')
      return
    end if
    if(x%is_dev()) then
      do j = 1, x%get_ncols()
        call i_cuda_multi_dev_gth(i, ixb + (j - 1)*n, n, idx, j, x)
      end do
    else
      call x%psb_i_base_multivect_type%gthzbuf(i, ixb, n, idx)
    end if
  end subroutine i_cuda_multi_gthzbuf

  subroutine i_cuda_multi_gthzbuf_col(i, ixb, n, idx, col, x)
    implicit none
    integer(psb_ipk_)           :: i, ixb, col
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    class(psb_i_multivect_cuda) :: x

    if(.not. allocated(x%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'gthzbuf_col')
      return
    end if
    if(x%is_dev()) then
      call i_cuda_multi_dev_gth(i, ixb, n, idx, col, x)
    else
      call x%psb_i_base_multivect_type%gthzbuf_col(i, ixb, n, idx, col)
    end if
  end subroutine i_cuda_multi_gthzbuf_col

  !
  ! Scatter: update every copy that is valid, and leave the state unchanged.
  ! In the sync state both copies are updated, so neither is invalidated.
  ! The parent routine is called on the host copy only when that copy is valid.
  !
  subroutine i_cuda_multi_sctb_buf(i, iyb, n, idx, beta, y)
    implicit none
    integer(psb_ipk_)           :: i, iyb
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    integer(psb_ipk_)              :: beta
    class(psb_i_multivect_cuda) :: y

    integer(psb_ipk_) :: j
    logical           :: was_sync

    if(.not. allocated(y%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'sctb_buf')
      return
    end if
    was_sync = y%is_sync()
    if(.not. y%is_host()) then
      do j = 1, y%get_ncols()
        call i_cuda_multi_dev_sct(i, iyb + (j - 1)*n, n, idx, j, beta, y)
      end do
    end if
    if(.not. y%is_dev()) call y%psb_i_base_multivect_type%sctb_buf(i, iyb, n, idx, beta)
    if(was_sync) call y%set_sync()
  end subroutine i_cuda_multi_sctb_buf

  subroutine i_cuda_multi_sctb_buf_col(i, iyb, n, idx, col, beta, y)
    implicit none
    integer(psb_ipk_)           :: i, iyb, col
    integer(psb_mpk_)           :: n
    class(psb_i_base_vect_type) :: idx
    integer(psb_ipk_)              :: beta
    class(psb_i_multivect_cuda) :: y
    
    logical :: was_sync

    if(.not. allocated(y%combuf)) then
      call psb_errpush(psb_err_alloc_dealloc_, 'sctb_buf_col')
      return
    end if
    was_sync = y%is_sync()
    if(.not. y%is_host()) call i_cuda_multi_dev_sct(i, iyb, n, idx, col, beta, y)
    if(.not. y%is_dev())  call y%psb_i_base_multivect_type%sctb_buf_col(i, iyb, n, idx, col, beta)
    if(was_sync) call y%set_sync()
  end subroutine i_cuda_multi_sctb_buf_col

  subroutine i_cuda_multi_free(x, info)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    class(psb_i_multivect_cuda), intent(inout)  :: x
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
  end subroutine i_cuda_multi_free

  function i_cuda_multi_get_nrows(x) result(res)
    implicit none
    class(psb_i_multivect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%m_nrows
  end function i_cuda_multi_get_nrows
  
  function i_cuda_multi_get_ncols(x) result(res)
    implicit none
    class(psb_i_multivect_cuda), intent(in) :: x
    integer(psb_ipk_) :: res

    res = x%m_ncols
  end function i_cuda_multi_get_ncols

  function i_cuda_multi_get_fmt() result(res)
    implicit none
    character(len=5) :: res
    res = 'iGPU'
  end function i_cuda_multi_get_fmt

  subroutine i_cuda_multi_sync(x)
    implicit none
    class(psb_i_multivect_cuda), intent(inout)  :: x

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
      call psb_errpush(info, 'i_cuda_multi_sync')
    end if
  end subroutine i_cuda_multi_sync

  subroutine i_cuda_multi_sync_space(x, info)
    use psb_realloc_mod
    implicit none
    class(psb_i_multivect_cuda), intent(inout)  :: x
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
        info = FallocMultiVecDevice(x%deviceVect, nh, mh, spgpu_type_int)
        if(info == psb_success_) call psb_realloc(getMultiVecDevicePitch(x%deviceVect), &
                          & getMultiVecDeviceCount(x%deviceVect), x%v, info, pad = izero)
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
                          & getMultiVecDeviceCount(x%deviceVect), x%v, info, pad = izero)
      end if
    end if
  end subroutine i_cuda_multi_sync_space

  function i_cuda_multi_is_dev(x) result(res)
    implicit none
    class(psb_i_multivect_cuda), intent(in) :: x
    logical :: res
  
    res = (x%state == is_dev)
  end function i_cuda_multi_is_dev
  
  function i_cuda_multi_is_host(x) result(res)
    implicit none
    class(psb_i_multivect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_host)
  end function i_cuda_multi_is_host

  function i_cuda_multi_is_sync(x) result(res)
    implicit none
    class(psb_i_multivect_cuda), intent(in) :: x
    logical :: res

    res = (x%state == is_sync)
  end function i_cuda_multi_is_sync

  subroutine i_cuda_multi_set_host(x)
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    
    x%state = is_host
  end subroutine i_cuda_multi_set_host

  subroutine i_cuda_multi_set_dev(x)
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    
    x%state = is_dev
  end subroutine i_cuda_multi_set_dev

  subroutine i_cuda_multi_set_sync(x)
    implicit none
    class(psb_i_multivect_cuda), intent(inout) :: x
    
    x%state = is_sync
  end subroutine i_cuda_multi_set_sync

  !!$  function i_cuda_multi_dot_v(n, x, y) result(res)
  !!$    implicit none
  !!$    class(psb_i_multivect_cuda), intent(inout)       :: x
  !!$    class(psb_i_base_multivect_type), intent(inout) :: y
  !!$    integer(psb_ipk_), intent(in)              :: n
  !!$    integer(psb_ipk_)                :: res
  !!$    integer(psb_ipk_), external      :: idot
  !!$    integer(psb_ipk_) :: info
  !!$    
  !!$    res = izero
  !!$    !
  !!$    ! Note: this is the gpu implementation.
  !!$    !  When we get here, we are sure that X is of
  !!$    !  TYPE psb_i_vect
  !!$    !
  !!$    select type(yy => y)
  !!$    type is (psb_i_base_multivect_type)
  !!$      if(x%is_dev()) call x%sync()
  !!$      res = idot(n, x%v, 1, yy%v, 1)
  !!$    type is (psb_i_multivect_cuda)
  !!$      if(x%is_host()) call x%sync()
  !!$      if(yy%is_host()) call yy%sync()
  !!$      info = dotMultiVecDevice(res, n, x%deviceVect, yy%deviceVect)
  !!$      if(info /= psb_success_) then 
  !!$        info = psb_err_internal_error_
  !!$        call psb_errpush(info, 'i_cuda_multi_dot_v')
  !!$      end if
  !!$
  !!$    class default
  !!$      ! y%sync is done in dot_a
  !!$      call x%sync()      
  !!$      res = y%dot(n, x%v)
  !!$    end select
  !!$  end function i_cuda_multi_dot_v

  !!$  function i_cuda_multi_dot_a(n, x, y) result(res)
  !!$    implicit none
  !!$    class(psb_i_multivect_cuda), intent(inout) :: x
  !!$    integer(psb_ipk_), intent(in)           :: y(:)
  !!$    integer(psb_ipk_), intent(in)        :: n
  !!$    integer(psb_ipk_)                :: res
  !!$    integer(psb_ipk_), external      :: idot
  !!$    
  !!$    if(x%is_dev()) call x%sync()
  !!$    res = idot(n, y, 1, x%v, 1)
  !!$  end function i_cuda_multi_dot_a
  
  !!$  subroutine i_cuda_multi_axpby_v(m, alpha, x, beta, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)              :: m
  !!$    class(psb_i_base_multivect_type), intent(inout) :: x
  !!$    class(psb_i_multivect_cuda), intent(inout)       :: y
  !!$    integer(psb_ipk_), intent (in)                :: alpha, beta
  !!$    integer(psb_ipk_), intent(out)             :: info
  !!$    integer(psb_ipk_) :: nx, ny
  !!$
  !!$    info = psb_success_
  !!$
  !!$    select type(xx => x)
  !!$    type is (psb_i_base_multivect_type)
  !!$      if((beta /= izero).and.(y%is_dev()))&
  !!$           & call y%sync()
  !!$      call psb_geaxpby(m, alpha, xx%v, beta, y%v, info)
  !!$      call y%set_host()
  !!$    type is (psb_i_multivect_cuda)
  !!$      ! Do something different here 
  !!$      if((beta /= izero).and.y%is_host())&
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
  !!$  end subroutine i_cuda_multi_axpby_v
  
  !!$  subroutine i_cuda_multi_axpby_a(m, alpha, x, beta, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)        :: m
  !!$    integer(psb_ipk_), intent(in)           :: x(:)
  !!$    class(psb_i_multivect_cuda), intent(inout) :: y
  !!$    integer(psb_ipk_), intent (in)          :: alpha, beta
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$
  !!$    if(y%is_dev()) call y%sync()
  !!$    call psb_geaxpby(m, alpha, x, beta, y%v, info)
  !!$    call y%set_host()
  !!$  end subroutine i_cuda_multi_axpby_a
  
  !!$  subroutine i_cuda_multi_mlt_v(x, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    class(psb_i_base_multivect_type), intent(inout) :: x
  !!$    class(psb_i_multivect_cuda), intent(inout)       :: y
  !!$    integer(psb_ipk_), intent(out)             :: info
  !!$
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    n = min(x%get_nrows(), y%get_nrows())
  !!$    select type(xx => x)
  !!$    type is (psb_i_base_multivect_type)
  !!$      if(y%is_dev()) call y%sync()
  !!$      do i=1, n
  !!$        y%v(i) = y%v(i) * xx%v(i)
  !!$      end do
  !!$      call y%set_host()
  !!$    type is (psb_i_multivect_cuda)
  !!$      ! Do something different here 
  !!$      if(y%is_host())  call y%sync()
  !!$      if(xx%is_host()) call xx%sync()
  !!$      info = axyMultiVecDevice(n, ione, xx%deviceVect, y%deviceVect)
  !!$      call y%set_dev()
  !!$    class default
  !!$      call xx%sync()
  !!$      call y%mlt(xx%v, info)
  !!$      call y%set_host()
  !!$    end select
  !!$
  !!$  end subroutine i_cuda_multi_mlt_v
  
  !!$  subroutine i_cuda_multi_mlt_a(x, y, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)           :: x(:)
  !!$    class(psb_i_multivect_cuda), intent(inout) :: y
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    call y%sync()
  !!$    call y%psb_i_base_multivect_type%mlt(x, info)
  !!$    call y%set_host()
  !!$  end subroutine i_cuda_multi_mlt_a
  
  !!$  subroutine i_cuda_multi_mlt_a_2(alpha, x, y, beta, z, info)
  !!$    use psi_serial_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)           :: alpha, beta
  !!$    integer(psb_ipk_), intent(in)           :: x(:)
  !!$    integer(psb_ipk_), intent(in)           :: y(:)
  !!$    class(psb_i_multivect_cuda), intent(inout) :: z
  !!$    integer(psb_ipk_), intent(out)       :: info
  !!$    integer(psb_ipk_) :: i, n
  !!$    
  !!$    info = psb_success_
  !!$    if(z%is_dev()) call z%sync()
  !!$    call z%psb_i_base_multivect_type%mlt(alpha, x, y, beta, info)
  !!$    call z%set_host()
  !!$  end subroutine i_cuda_multi_mlt_a_2
  !!$
  !!$  subroutine i_cuda_multi_mlt_v_2(alpha, x, y, beta, z, info, conjgx, conjgy)
  !!$    use psi_serial_mod
  !!$    use psb_string_mod
  !!$    implicit none
  !!$    integer(psb_ipk_), intent(in)                 :: alpha, beta
  !!$    class(psb_i_base_multivect_type), intent(inout) :: x
  !!$    class(psb_i_base_multivect_type), intent(inout) :: y
  !!$    class(psb_i_multivect_cuda), intent(inout)       :: z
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
  !!$    type is (psb_i_multivect_cuda)
  !!$      select type (yy => y) 
  !!$      type is (psb_i_multivect_cuda)
  !!$        if(xx%is_host()) call xx%sync()
  !!$        if(yy%is_host()) call yy%sync()
  !!$        ! Z state is irrelevant: it will be done on the GPU. 
  !!$        info = axybzMultiVecDevice(n, alpha, xx%deviceVect, &
  !!$             & yy%deviceVect, beta, z%deviceVect)
  !!$        call z%set_dev()
  !!$      class default
  !!$        call xx%sync()
  !!$        call yy%sync()
  !!$        call z%psb_i_base_multivect_type%mlt(alpha, xx, yy, beta, info)
  !!$        call z%set_host()
  !!$      end select
  !!$      
  !!$    class default
  !!$      call x%sync()
  !!$      call y%sync()
  !!$      call z%psb_i_base_multivect_type%mlt(alpha, x, y, beta, info)
  !!$      call z%set_host()
  !!$    end select
  !!$  end subroutine i_cuda_multi_mlt_v_2

  subroutine i_cuda_multi_set_scal(x, val, rfirst, rlast)
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)                  :: val
    integer(psb_ipk_), optional :: rfirst, rlast
        
    integer(psb_ipk_) :: info

    if(x%is_dev()) call x%sync()
    call x%psb_i_base_multivect_type%set_scal(val, rfirst = rfirst, rlast = rlast)
    call x%set_host()
  end subroutine i_cuda_multi_set_scal

  subroutine i_cuda_multi_set_vect(x, val)
    class(psb_i_multivect_cuda), intent(inout)  :: x
    integer(psb_ipk_), intent(in)                  :: val(:, :)

    integer(psb_ipk_) :: nr, info

    if(x%is_dev()) call x%sync()
    call x%psb_i_base_multivect_type%set_vect(val)
    call x%set_host()
  end subroutine i_cuda_multi_set_vect




  subroutine i_cuda_multi_vect_finalize(x)
    use psi_serial_mod
    use psb_realloc_mod
    implicit none
    type(psb_i_multivect_cuda), intent(inout) :: x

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
  end subroutine i_cuda_multi_vect_finalize
end module psb_i_cuda_multivect_mod
