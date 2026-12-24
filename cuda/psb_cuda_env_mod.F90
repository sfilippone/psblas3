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
  

module psb_cuda_env_mod
  use psb_base_mod
  use iso_c_binding
  use base_cusparse_mod
  use core_mod

  !  interface psb_cuda_init
  !    module procedure psb_cuda_init
  !  end interface
  
  interface 
    function psb_cudaGetHandle() result(res) &
            & bind(c, name = 'psb_cudaGetHandle')
      use iso_c_binding   
      type(c_ptr) :: res
    end function psb_cudaGetHandle
  end interface

  interface 
    function psb_cudaGetStream()  result(res)&
            & bind(c, name = 'psb_cudaGetStream')
      use iso_c_binding   
      type(c_ptr) :: res
    end function psb_cudaGetStream
  end interface

  interface 
    function psb_C_gpu_init(dev) result(res) &
            & bind(c, name = 'gpuInit')
      use iso_c_binding   
      integer(c_int), value :: dev
      integer(c_int)  :: res
    end function psb_C_gpu_init
  end interface

  interface 
    function psb_cuda_inner_getDeviceCount() result(res) &
            & bind(c, name = 'getDeviceCount')
      use iso_c_binding   
      integer(c_int)  :: res
    end function psb_cuda_inner_getDeviceCount
  end interface

  interface 
    function psb_cuda_getDevice() result(res) &
            & bind(c, name = 'getDevice')
      use iso_c_binding   
      integer(c_int)  :: res
    end function psb_cuda_getDevice
  end interface

  interface 
    function psb_cuda_setDevice(dev) result(res) &
            & bind(c, name = 'setDevice')
      use iso_c_binding   
      integer(c_int), value :: dev
      integer(c_int)  :: res
    end function psb_cuda_setDevice
  end interface
  
  interface 
    subroutine psb_cudaCreateHandle() &
              & bind(c, name = 'psb_cudaCreateHandle')
      use iso_c_binding   
    end subroutine psb_cudaCreateHandle
  end interface

  interface 
    subroutine psb_cudaSetStream(handle, stream) &
              & bind(c, name = 'psb_cudaSetStream')
      use iso_c_binding   
      type(c_ptr), value  :: handle, stream
    end subroutine psb_cudaSetStream
  end interface

  interface 
    subroutine psb_cudaDestroyHandle() &
              & bind(c, name = 'psb_cudaDestroyHandle')
      use iso_c_binding   
    end subroutine psb_cudaDestroyHandle
  end interface

  interface 
    subroutine psb_cuda_innerReset() &
              & bind(c, name = 'cudaReset')
      use iso_c_binding   
    end subroutine psb_cuda_innerReset
  end interface
  
  interface
    ! Device reset, after MPI_Finalize if MPI has handled device buffers
    subroutine psi_c_cuda_reset() &
              & bind(c, name = 'psi_c_cuda_reset')
    end subroutine psi_c_cuda_reset
  end interface

  interface 
    subroutine psb_cuda_innerClose() &
              & bind(c, name = 'gpuClose')
      use iso_c_binding   
    end subroutine psb_cuda_innerClose
  end interface

  interface 
    function psb_C_DeviceHasUVA() result(res) &
            & bind(c, name = 'DeviceHasUVA')
      use iso_c_binding   
      integer(c_int)  :: res
    end function psb_C_DeviceHasUVA
  end interface

  interface 
    function psb_C_get_MultiProcessors() result(res) &
            & bind(c, name = 'getGPUMultiProcessors')
      use iso_c_binding
      integer(c_int)  :: res
    end function psb_C_get_MultiProcessors

    function psb_C_get_MemoryBusWidth() result(res) &
            & bind(c, name = 'getGPUMemoryBusWidth')
      use iso_c_binding
      integer(c_int) :: res
    end function psb_C_get_MemoryBusWidth

#if(PSB_CUDA_VERSION >= 13000)    
    function psb_C_get_MemoryClockRate(dev) result(res) &
            & bind(c, name = 'getGPUMemoryClockRate')
      use iso_c_binding
      integer(c_int), value :: dev
      integer(c_int)  :: res
    end function psb_C_get_MemoryClockRate
#else
    function psb_C_get_MemoryClockRate() result(res) &
            & bind(c, name = 'getGPUMemoryClockRate')
      use iso_c_binding
      integer(c_int)  :: res
    end function psb_C_get_MemoryClockRate
#endif

    function psb_C_get_WarpSize() result(res) &
            & bind(c, name = 'getGPUWarpSize')
      use iso_c_binding
      integer(c_int)  :: res
    end function psb_C_get_WarpSize

    function psb_C_get_MaxThreadsPerMP() result(res) &
            & bind(c, name = 'getGPUMaxThreadsPerMP')
      use iso_c_binding
      integer(c_int)  :: res
    end function psb_C_get_MaxThreadsPerMP

    function psb_C_get_MaxRegistersPerBlock() result(res) &
            & bind(c, name = 'getGPUMaxRegistersPerBlock')
      use iso_c_binding
      integer(c_int)  :: res
    end function psb_C_get_MaxRegistersPerBlock
  end interface

  interface 
    subroutine psb_C_cpy_NameString(cstring) &
              & bind(c, name = 'cpyGPUNameString')
      use iso_c_binding
      character(c_char) :: cstring(*) 
    end subroutine psb_C_cpy_NameString
  end interface

  logical, private, save  :: gpu_do_maybe_free_buffer = .false.
  integer(c_int), private, save :: myDevice
  
  !
  ! Halo exchange on device buffers with CUDA-aware MPI. Set at psb_cuda_init
  ! from PSB_CUDA_AWARE (0/1/auto) and what the MPI library reports.
  !
  logical, private, save :: gpu_dev_comm = .false.

  interface
    function psi_c_cuda_aware_mpi() result(res) &
              & bind(c, name = 'psi_c_cuda_aware_mpi')
      use iso_c_binding
      integer(c_int) :: res
    end function psi_c_cuda_aware_mpi

    function psi_c_node_local_rank(fortran_comm) result(res) &
              & bind(c, name = 'psi_c_node_local_rank')
      use iso_c_binding
      integer(c_int), value :: fortran_comm
      integer(c_int) :: res
    end function psi_c_node_local_rank

    function psi_c_cuda_comm_buf_acquire(nbytes,buf) result(res) &
              & bind(c, name = 'psi_c_cuda_comm_buf_acquire')
      use iso_c_binding
      integer(c_size_t), value :: nbytes
      type(c_ptr) :: buf
      integer(c_int) :: res
    end function psi_c_cuda_comm_buf_acquire

    subroutine psi_c_cuda_comm_buf_release() &
              & bind(c, name = 'psi_c_cuda_comm_buf_release')
    end subroutine psi_c_cuda_comm_buf_release

    subroutine psi_c_cuda_comm_buf_free() &
              & bind(c, name = 'psi_c_cuda_comm_buf_free')
    end subroutine psi_c_cuda_comm_buf_free

    function psi_c_cuda_comm_buf_reserve(nbytes) result(res) &
              & bind(c, name = 'psi_c_cuda_comm_buf_reserve')
      use iso_c_binding
      integer(c_size_t), value :: nbytes
      integer(c_int) :: res
    end function psi_c_cuda_comm_buf_reserve

  end interface

contains

  function psb_cuda_get_dev_comm() result(res)
    logical :: res
    res = gpu_dev_comm
  end function psb_cuda_get_dev_comm

  subroutine psb_cuda_set_dev_comm(val)
    logical, intent(in) :: val
    gpu_dev_comm = val
  end subroutine psb_cuda_set_dev_comm

  !
  ! Shared device communication buffer (one per process) for the halo
  ! exchange on device buffers: .true. and BUF set if taken, .false. if
  ! CUDA-aware exchange is off, the buffer is held by another exchange or
  ! it cannot be allocated (the caller then uses the host buffers).
  !
  function psb_cuda_comm_buf_acquire(nbytes, buf) result(res)
    integer(c_size_t), intent(in) :: nbytes
    type(c_ptr), intent(out)      :: buf
    logical :: res

    buf = c_null_ptr
    res = .false.
    if(.not. gpu_dev_comm) return
    res = (psi_c_cuda_comm_buf_acquire(nbytes, buf) == 0)
  end function psb_cuda_comm_buf_acquire

  !
  ! Make the shared buffer at least NBYTES long. Called by psb_geasb, so that
  ! the buffer does not grow inside a solve.
  ! BUFFER_IS_NEW: -1 the exchange does not use device buffers (same answer on
  ! all the processes), 0 same buffer as before, 1 new buffer.
  !
  subroutine psb_cuda_comm_buf_reserve(nbytes, buffer_is_new)
    integer(c_size_t), intent(in)  :: nbytes
    integer(psb_ipk_), intent(out) :: buffer_is_new

    buffer_is_new = -1
    if(gpu_dev_comm) buffer_is_new = psi_c_cuda_comm_buf_reserve(nbytes)
  end subroutine psb_cuda_comm_buf_reserve

  subroutine psb_cuda_comm_buf_release()
    call psi_c_cuda_comm_buf_release()
  end subroutine psb_cuda_comm_buf_release

  function psb_cuda_get_maybe_free_buffer() result(res)
    logical :: res
    res = gpu_do_maybe_free_buffer
  end function psb_cuda_get_maybe_free_buffer

  subroutine psb_cuda_set_maybe_free_buffer(val)
    logical, intent(in) :: val

    gpu_do_maybe_free_buffer = val
  end subroutine psb_cuda_set_maybe_free_buffer
  
  ! !!!!!!!!!!!!!!!!!!!!!!
  !
  ! Environment handling 
  !
  ! !!!!!!!!!!!!!!!!!!!!!!
  subroutine psb_cuda_init(ctxt, dev)
    use psb_penv_mod
    use psb_const_mod
    use psb_error_mod
    type(psb_ctxt_type), intent(in) :: ctxt
    integer, intent(in), optional :: dev

    integer :: np, npavail, iam, info, count, dev_, mode
    integer(c_int) :: context_comm, node_rank
    integer(psb_ipk_) :: err_act

    info = psb_success_
    call psb_erractionsave(err_act)
#if defined(PSB_SERIAL_MPI) 
    iam = 0
    np  = 1
#else
    call psb_info(ctxt, iam, np)
#endif

    count = psb_cuda_getDeviceCount()

    !
    ! MPI communicator of the context, to be passed to the C function called
    ! below. The C side cannot read CTXT, which is a Fortran derived type, so
    ! it receives the Fortran handle (an integer) and converts it with
    ! MPI_Comm_f2c.
    ! MPI_COMM_WORLD could be wrong here, because PSBLAS may run on a subset
    ! of the processes and the collective calls would wait for the other ones
    ! forever.
    !
    context_comm = psb_get_mpi_comm(ctxt)

    ! Rank of this process in its node. Collective, so it is called by every
    ! process, even by those that will not use the result
    node_rank = psi_c_node_local_rank(context_comm)

    if(present(dev)) then 
      info = psb_C_gpu_init(dev)
      myDevice = dev
    else
      if(count > 0) then 
        !
        ! Assign the devices of a node in turn to the processes of that node.
        ! With 4 processes and 2 devices on a node, the processes get devices
        ! 0, 1, 0, 1.
        ! The rank in the node is used instead of IAM, because the ranks of
        ! the processes on a node are not always consecutive, and some devices
        ! could be left unused.
        !
        dev_ = mod(node_rank, count)
      else
        dev_ = 0
      end if
      info = psb_C_gpu_init(dev_)
      myDevice = dev_
    end if

    if(info == psb_success_) info = initFcusparse()
    if(info /= psb_success_) then 
      call psb_errpush(psb_err_internal_error_, 'psb_cuda_init')
      goto 9999
    end if

    call psb_cudaCreateHandle()
    
    !
    ! Halo exchange on device buffers or through the host.
    !   0  host
    !   1  device, MPI declares CUDA support
    !   2  device, forced by the user but not confirmed by MPI
    ! The minimum over the processes is used, so that all of them make the
    ! same choice. One process on the host is enough to use the host everywhere.
    !
    mode = psi_c_cuda_aware_mpi()
    call psb_min(ctxt, mode)
    gpu_dev_comm = (mode > 0)

    if(iam == 0) then
      if(gpu_dev_comm) then
        write(psb_out_unit,'(a)') ' PSBLAS CUDA: halo exchange on device buffers (CUDA-aware MPI)'
        if(mode == 2) then
          write(psb_err_unit,'(a)') &
               & ' [WARN] PSBLAS CUDA: CUDA-aware MPI was forced, but MPI does not confirm CUDA support.'
          write(psb_err_unit,'(a)') &
               & ' [WARN] If the program crashes in an MPI call, set PSB_CUDA_AWARE=0 to use host buffers.'
          flush(psb_err_unit)
        end if
      else
        write(psb_out_unit,'(a)') ' PSBLAS CUDA: halo exchange through host buffers'
      end if
    end if
    call psb_erractionrestore(err_act)
    return

  9999 call psb_error_handler(ctxt, err_act)
    return
  end subroutine psb_cuda_init

  subroutine psb_cuda_DeviceSync()
    call psb_cudaSync()
  end subroutine psb_cuda_DeviceSync

  function psb_cuda_getDeviceCount() result(res)
    integer :: res
    res = psb_cuda_inner_getDeviceCount()
  end function psb_cuda_getDeviceCount

  subroutine psb_cuda_exit()
    integer :: res
    call psi_c_cuda_comm_buf_free()
    res = closeFcusparse()
    call psb_cuda_innerClose()
    call psi_c_cuda_reset()
  end subroutine psb_cuda_exit

  function psb_cuda_DeviceHasUVA() result(res)
    logical :: res
    res = (psb_C_DeviceHasUVA() == 1)
  end function psb_cuda_DeviceHasUVA

  function psb_cuda_MultiProcessors() result(res)     
    integer(psb_ipk_) :: res
    res = psb_C_get_MultiProcessors()
  end function psb_cuda_MultiProcessors

  function psb_cuda_MaxRegistersPerBlock() result(res)     
    integer(psb_ipk_) :: res
    res = psb_C_get_MaxRegistersPerBlock()
  end function psb_cuda_MaxRegistersPerBlock

  function psb_cuda_MaxThreadsPerMP() result(res)     
    integer(psb_ipk_) :: res
    res = psb_C_get_MaxThreadsPerMP()
  end function psb_cuda_MaxThreadsPerMP

  function psb_cuda_WarpSize() result(res)     
    integer(psb_ipk_) :: res
    res = psb_C_get_WarpSize()
  end function psb_cuda_WarpSize

  function psb_cuda_MemoryClockRate() result(res)     
    integer(psb_ipk_) :: res
#if(PSB_CUDA_VERSION >= 13000)    
    res = psb_C_get_MemoryClockRate(myDevice)
#else
    res = psb_C_get_MemoryClockRate()
#endif
  end function psb_cuda_MemoryClockRate

  function psb_cuda_MemoryBusWidth() result(res)     
    integer(psb_ipk_) :: res
    res = psb_C_get_MemoryBusWidth()
  end function psb_cuda_MemoryBusWidth

  function psb_cuda_MemoryPeakBandwidth() result(res)     
    real(psb_dpk_) :: res
    ! Formula here: 2*ClockRate(KHz)*BusWidth(bit)
    ! normalization: bit/byte, KHz/MHz
    ! output: MBytes/s
#if PSB_CUDA_VERSION >= 13000
    res = 2.d0 * 0.125d0 * 1.d-3 * psb_C_get_MemoryBusWidth() * psb_C_get_MemoryClockRate(myDevice)
#else
    res = 2.d0 * 0.125d0 * 1.d-3 * psb_C_get_MemoryBusWidth() * psb_C_get_MemoryClockRate()
#endif
  end function psb_cuda_MemoryPeakBandwidth

  function psb_cuda_DeviceName() result(res)     
    character(len=256)  :: res

    character :: cstring(256)
    call psb_C_cpy_NameString(cstring)
    call psb_stringc2f(cstring, res)
  end function psb_cuda_DeviceName
end module psb_cuda_env_mod