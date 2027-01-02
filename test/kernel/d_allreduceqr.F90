! Benchmark the double-precision distributed thin QR.
! Standard input on rank zero: global_rows columns repetitions [CPU|GPU [TSQR|CHOLESKY [k [s]]]].
program d_allreduceqr
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod, only : psb_cuda_init, psb_cuda_exit, psb_cuda_get_dev_comm, &
    psb_cuda_getDeviceCount, psb_cuda_DeviceSync, psb_i_vect_cuda, psb_d_multivect_cuda
#endif
!$ use omp_lib, only : omp_get_num_threads
  implicit none

  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type) :: desc
  type(psb_d_multivect_type) :: x, saved, residual
  type(psb_i_base_vect_type), target :: cpu_index
  type(psb_d_base_multivect_type), target :: cpu_panel
  class(psb_i_base_vect_type), pointer :: imold => cpu_index
  class(psb_d_base_multivect_type), pointer :: mvmold => cpu_panel
#if defined(PSB_HAVE_CUDA)
  type(psb_i_vect_cuda), target :: gpu_index
  type(psb_d_multivect_cuda), target :: gpu_panel
#endif
  character(len=32) :: fmt, method
  integer(psb_mpk_) :: iam, np
  integer(psb_ipk_) :: n, repetitions, nr, nth, i, j, rep, info, k
  integer(psb_epk_) :: matrix_bytes, desc_bytes, tasks
  integer(psb_lpk_) :: m, block, remainder
  integer(psb_lpk_), allocatable :: rows(:)
  real(psb_dpk_), allocatable :: original(:,:), r(:,:), root_r(:,:), gram(:,:), col_norms(:)
  real(psb_dpk_) :: input_norm, s
  real(psb_dpk_) :: t0, setup_time, elapsed, total_time, min_time, max_time, position
  real(psb_dpk_) :: warmup_time, reset_time, validation_time
  real(psb_dpk_) :: reconstruction, orthogonality, triangularity, agreement, tol, qr_flops
  real(psb_dpk_) :: errors(4)
  logical :: passed, use_gpu, has_shift, shifted_once
  real(psb_dpk_), parameter :: pi = acos(-1.0_psb_dpk_)

  call psb_init(ctxt)
  call psb_info(ctxt, iam, np)
  if (iam < 0 .or. np < 1) stop 1

  nth = 1
!$omp parallel shared(nth)
!$omp master
!$ nth = omp_get_num_threads()
!$omp end master
!$omp end parallel
  call get_parms()
  use_gpu = (fmt == 'GPU')
  shifted_once = (method == 'CHOLESKY' .and. k == 1 .and. s > dzero)
  if (use_gpu) then
#if defined(PSB_HAVE_CUDA)
    if (m < np) call check(psb_err_invalid_input_, 'GPU QR requires at least one row per rank')
    if (psb_cuda_getDeviceCount() < 1) call check(psb_err_invalid_input_, 'no CUDA device available')
    call psb_cuda_init(ctxt)
    if (method == 'TSQR' .and. np > 1 .and. .not. psb_cuda_get_dev_comm()) &
      call check(psb_err_invalid_input_, 'distributed GPU TSQR requires CUDA-aware MPI')
    imold => gpu_index
    mvmold => gpu_panel
#else
    call check(psb_err_invalid_input_, 'GPU requested but this benchmark was built without CUDA')
#endif
  end if

  call psb_barrier(ctxt)
  t0 = psb_wtime()
  block = m/np
  remainder = mod(m,int(np,psb_lpk_))
  if (block + merge(1_psb_lpk_,0_psb_lpk_,remainder > 0) > huge(nr)) &
    call check(psb_err_invalid_mvect_size_, 'local row count exceeds the PSBLAS index range')
  nr = int(block,psb_ipk_)
  if (iam < remainder) nr = nr + 1
  call psb_cdall(ctxt,desc,info,nl=nr)
  call check(info, 'allocate descriptor')
  call psb_geall(x,desc,info,n=n)
  call check(info, 'allocate multivector')
  rows = desc%get_global_indices()
  allocate(original(nr,n), r(n,n), root_r(n,n), gram(n,n), stat=info)
  if (info /= 0) call check(psb_err_alloc_dealloc_, 'allocate benchmark arrays')

  ! Mix neighboring columns of a cosine basis to obtain reproducible,
  ! full-rank input with nonorthogonal columns on any block partition.
  do j = 1, n
    do i = 1, nr
      position = pi*(real(rows(i),psb_dpk_)-0.5_psb_dpk_)/real(m,psb_dpk_)
      original(i,j) = cos((j-1)*position)
      if (j > 1) original(i,j) = original(i,j) + 0.25_psb_dpk_*cos((j-2)*position)
    end do
  end do
  if (nr > 0) then
    call psb_geins(nr,rows,original,x,desc,info)
    call check(info, 'insert multivector rows')
  end if
  deallocate(rows,original)
  call psb_cdasb(desc,info,mold=imold)
  call check(info, 'assemble descriptor')
  call psb_geasb(x,desc,info,mold=mvmold,n=n)
  call check(info, 'assemble multivector')
  if (x%get_fmt() /= mvmold%get_fmt()) &
    call check(psb_err_invalid_mvect_state_, 'requested QR format unavailable')

  ! QR overwrites x. Keep the assembled input on the same device for resets.
  call psb_geasb(saved,desc,info,mold=mvmold,n=n,scratch=.true.)
  call check(info, 'allocate saved input')
  call psb_geaxpby(done,x,dzero,saved,desc,info)
  call check(info, 'save input')
  call psb_geasb(residual,desc,info,mold=mvmold,n=n,scratch=.true.)
  call check(info, 'allocate reconstruction residual')
  col_norms = psb_genrm2(saved,desc,info)
  call check(info, 'compute input column norms')
  input_norm = norm2(col_norms)
  if (.not. ieee_is_finite(input_norm) .or. input_norm <= dzero) &
    call check(psb_err_invalid_input_, 'invalid input norm')
#if defined(PSB_HAVE_CUDA)
  if (use_gpu) call psb_cuda_DeviceSync()
#endif
  call psb_barrier(ctxt)
  setup_time = psb_wtime() - t0
  call psb_amx(ctxt,setup_time)

  ! Warm up the QR and its communication path before taking timings.
  r = dzero
  call psb_barrier(ctxt)
  t0 = psb_wtime()
  call factor()
#if defined(PSB_HAVE_CUDA)
  if (use_gpu) call psb_cuda_DeviceSync()
#endif
  warmup_time = psb_wtime() - t0
  call check(info, 'warm-up QR')
  call psb_amx(ctxt,warmup_time)

  reset_time = dzero
  validation_time = dzero
  total_time = dzero
  min_time = huge(min_time)
  max_time = dzero
  errors = dzero
  tol = 100*epsilon(done)*sqrt(real(m,psb_dpk_))
  do rep = 1, repetitions
    ! Complete the copy before timing QR.
    t0 = psb_wtime()
    call psb_geaxpby(done,saved,dzero,x,desc,info)
#if defined(PSB_HAVE_CUDA)
    if (use_gpu) call psb_cuda_DeviceSync()
#endif
    elapsed = psb_wtime() - t0
    call check(info, 'restore input')
    call psb_amx(ctxt,elapsed)
    reset_time = reset_time + elapsed

    call psb_barrier(ctxt)
    t0 = psb_wtime()
    call factor()
#if defined(PSB_HAVE_CUDA)
    if (use_gpu) call psb_cuda_DeviceSync()
#endif
    elapsed = psb_wtime() - t0
    call check(info, 'timed QR')
    call psb_amx(ctxt,elapsed)
    total_time = total_time + elapsed
    min_time = min(min_time,elapsed)
    max_time = max(max_time,elapsed)
    t0 = psb_wtime()
    call validate()
    elapsed = psb_wtime() - t0
    call psb_amx(ctxt,elapsed)
    validation_time = validation_time + elapsed
  end do

  matrix_bytes = x%sizeof() + saved%sizeof() + residual%sizeof()
  desc_bytes = desc%sizeof()
  tasks = nth
  call psb_sum(ctxt,matrix_bytes)
  call psb_sum(ctxt,desc_bytes)
  call psb_sum(ctxt,tasks)
  passed = all(errors <= tol)
  if (iam == psb_root_) then
    ! Reference work for a sequential Householder factorization and explicit thin Q.
    qr_flops = 4*real(n,psb_dpk_)**2*(real(m,psb_dpk_)-real(n,psb_dpk_)/3)
    write(psb_out_unit,'(a)') 'Double-precision AllReduce QR'
    write(psb_out_unit,'("Format                      : ",a)') trim(fmt)
    write(psb_out_unit,'("QR method                   : ",a)') trim(method)
    if (method == 'CHOLESKY') then
      write(psb_out_unit,'("Cholesky QR passes          : ",i12)') k
      if (k == 3 .and. .not. has_shift) then
        write(psb_out_unit,'(a)') 'First-pass shift            : automatic'
      else
        write(psb_out_unit,'("First-pass shift            : ",es12.5)') s
      end if
    end if
    write(psb_out_unit,'("Number of processes         : ",i12)') np
    write(psb_out_unit,'("Number of threads on root   : ",i12)') nth
    write(psb_out_unit,'("Total number of tasks       : ",i12)') tasks
    write(psb_out_unit,'("Global rows                 : ",i12)') m
    write(psb_out_unit,'("Columns                     : ",i12)') n
    write(psb_out_unit,'("Timed factorizations        : ",i12)') repetitions
    write(psb_out_unit,'("Multivector memory (bytes)  : ",i12)') matrix_bytes
    write(psb_out_unit,'("Descriptor memory (bytes)   : ",i12)') desc_bytes
    write(psb_out_unit,'("Setup time (s)              : ",es12.5)') setup_time
    write(psb_out_unit,'("Warm-up QR time (ms)        : ",es12.5)') 1000*warmup_time
    write(psb_out_unit,'("Mean input reset (ms)       : ",es12.5)') 1000*reset_time/repetitions
    write(psb_out_unit,'("Mean validation (ms)        : ",es12.5)') 1000*validation_time/repetitions
    write(psb_out_unit,'("Total QR time (s)           : ",es12.5)') total_time
    write(psb_out_unit,'("Mean QR time (ms)           : ",es12.5)') 1000*total_time/repetitions
    write(psb_out_unit,'("Min/max QR time (ms)        : ",2es13.5)') 1000*min_time, 1000*max_time
    if (total_time > dzero) &
      write(psb_out_unit,'("Effective thin-QR MFLOP/s   : ",es12.5)') (qr_flops*repetitions/total_time)/1.0e6_psb_dpk_
    write(psb_out_unit,'("Max relative reconstruction : ",es12.5)') errors(1)
    if (shifted_once) then
      write(psb_out_unit,'("Max shifted Gram error      : ",es12.5)') errors(2)
    else
      write(psb_out_unit,'("Max orthogonality error     : ",es12.5)') errors(2)
    end if
    write(psb_out_unit,'("Max relative lower R entry  : ",es12.5)') errors(3)
    write(psb_out_unit,'("Max relative R disagreement : ",es12.5)') errors(4)
    write(psb_out_unit,'("Accuracy tolerance          : ",es12.5)') tol
    write(psb_out_unit,'(2a)') 'Validation                  : ', trim(merge('PASS','FAIL',passed))
  end if

  call psb_gefree(residual,desc,info)
  call check(info, 'free reconstruction residual')
  call psb_gefree(saved,desc,info)
  call check(info, 'free saved input')
  call psb_gefree(x,desc,info)
  call check(info, 'free multivector')
  call psb_cdfree(desc,info)
  call check(info, 'free descriptor')
#if defined(PSB_HAVE_CUDA)
  if (use_gpu) call psb_cuda_exit()
#endif
  call psb_exit(ctxt)
  if (.not. passed) stop 1

contains
  subroutine get_parms()
    integer :: status, comment
    character(len=512) :: line, k_arg, s_arg

    if (iam == psb_root_) then
      m = 0
      n = 0
      repetitions = 0
      fmt = 'CPU'
      method = 'TSQR'
      k = 2
      s = dzero
      k_arg = ''
      s_arg = ''
      ! A list-directed terminator preserves defaults for missing fields.
      read(psb_inp_unit,'(a)',iostat=status) line
      if (status == 0) then
        comment = scan(line,'!#')
        if (comment > 0) line(comment:) = ' '
        line = trim(line)//' /'
        read(line,*,iostat=status) m, n, repetitions, fmt, method, k_arg, s_arg
      end if
      if (status /= 0) &
        call check(psb_err_invalid_input_, 'expected global_rows columns repetitions [CPU|GPU [TSQR|CHOLESKY [k [s]]]]')
      fmt = psb_toupper(fmt)
      method = psb_toupper(method)
      if (fmt /= 'CPU' .and. fmt /= 'GPU') &
        call check(psb_err_invalid_input_, 'format must be CPU or GPU')
      if (method /= 'TSQR' .and. method /= 'CHOLESKY') &
        call check(psb_err_invalid_input_, 'method must be TSQR or CHOLESKY')
      has_shift = (s_arg /= '')
      if (method == 'TSQR' .and. (k_arg /= '' .or. has_shift)) &
        call check(psb_err_invalid_input_, 'k and s apply only to CHOLESKY')
      if (k_arg /= '') read(k_arg,*,iostat=status) k
      if (status /= 0) call check(psb_err_invalid_input_, 'invalid k')
      if (k < 1) call check(psb_err_invalid_input_, 'require k >= 1')
      if (has_shift) read(s_arg,*,iostat=status) s
      if (status /= 0) call check(psb_err_invalid_input_, 'invalid s')
      if (.not. ieee_is_finite(s)) call check(psb_err_invalid_input_, 'require finite s')
      if (s < dzero) call check(psb_err_invalid_input_, 'require s >= 0')
      if (n < 1 .or. m < n .or. repetitions < 1) &
        call check(psb_err_invalid_input_, 'require rows >= columns >= 1 and repetitions >= 1')
      if (n > huge(0_psb_mpk_)/n) &
        call check(psb_err_invalid_mvect_size_, 'column count exceeds the QR message size limit')
    end if
    call psb_bcast(ctxt,m)
    call psb_bcast(ctxt,n)
    call psb_bcast(ctxt,repetitions)
    call psb_bcast(ctxt,fmt)
    call psb_bcast(ctxt,method)
    call psb_bcast(ctxt,k)
    call psb_bcast(ctxt,has_shift)
    call psb_bcast(ctxt,s)
  end subroutine get_parms

  subroutine factor()
    if (method == 'TSQR') then
      call psb_geqr(x,r,desc,info)
    else if (has_shift) then
      call psb_gecholeskyqr(x,r,desc,info,k,s)
    else
      call psb_gecholeskyqr(x,r,desc,info,k)
    end if
  end subroutine factor

  subroutine validate()
    real(psb_dpk_) :: rscale
    integer(psb_ipk_) :: col

    ! Compute ||A - QR||_F from the distributed residual's column norms.
    call psb_geaxpby(x,r,residual,desc,info)
    call check(info, 'form QR product')
    call psb_geaxpby(done,saved,-done,residual,desc,info)
    call check(info, 'form reconstruction residual')
    col_norms = psb_genrm2(residual,desc,info)
    call check(info, 'compute residual column norms')
    reconstruction = norm2(col_norms)/input_norm

    call psb_gedots(x,x,gram,desc,info)
    call check(info, 'compute Gram matrix of Q')
    do col = 1, n
      gram(col,col) = gram(col,col) - done
    end do
    if (shifted_once) then
      ! A single shifted pass satisfies R^T (Q^T Q - I) R + s I = 0.
      rscale = max(maxval(abs(r)),tiny(done))
      root_r = r/rscale
      gram = matmul(transpose(root_r),matmul(gram,root_r))
      do col = 1, n
        gram(col,col) = gram(col,col) + s/rscale/rscale
      end do
    end if
    orthogonality = norm2(norm2(gram,dim=1))/sqrt(real(n,psb_dpk_))

    root_r = r
    call psb_bcast(ctxt,root_r)
    rscale = max(maxval(abs(root_r)),tiny(done))
    triangularity = dzero
    do col = 1, n-1
      triangularity = max(triangularity,maxval(abs(r(col+1:,col)))/rscale)
    end do
    agreement = maxval(abs(r-root_r))/rscale
    if (.not. all(ieee_is_finite(gram)) .or. .not. all(ieee_is_finite(r)) .or. &
        .not. all(ieee_is_finite(col_norms)) .or. &
        .not. all(ieee_is_finite([reconstruction,orthogonality,triangularity,agreement]))) then
      errors = huge(done)
    else
      errors = max(errors, [reconstruction,orthogonality,triangularity,agreement])
    end if
    call psb_amx(ctxt,errors)
  end subroutine validate

  subroutine check(status,stage)
    integer(psb_ipk_), intent(in) :: status
    character(*), intent(in) :: stage
    if (status == psb_success_) return
    write(psb_err_unit,'(a,i0,3a,i0)') 'Rank ', iam, ': ', stage, ' failed with status ', status
    call psb_abort(ctxt)
    stop 1
  end subroutine check
end program d_allreduceqr
