! Benchmark the double-precision distributed thin QR.
! Read global rows, columns, and repetitions from standard input on rank zero.
program d_allreduceqr
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod
!$ use omp_lib, only : omp_get_num_threads
  implicit none

  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type) :: desc
  type(psb_d_multivect_type) :: x
  integer(psb_mpk_) :: iam, np
  integer(psb_ipk_) :: n, repetitions, nr, nth, i, j, rep, info
  integer(psb_epk_) :: matrix_bytes, desc_bytes, tasks
  integer(psb_lpk_) :: m, first, block, remainder
  real(psb_dpk_), allocatable :: original(:,:), q(:,:), r(:,:), root_r(:,:), gram(:,:)
  real(psb_dpk_) :: t0, setup_time, elapsed, total_time, min_time, max_time, position
  real(psb_dpk_) :: reconstruction, orthogonality, triangularity, agreement, tol, qr_flops
  real(psb_dpk_) :: errors(4)
  logical :: passed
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

  call psb_barrier(ctxt)
  t0 = psb_wtime()
  block = m/np
  remainder = mod(m,int(np,psb_lpk_))
  if (block + merge(1_psb_lpk_,0_psb_lpk_,remainder > 0) > huge(nr)) &
    call check(psb_err_invalid_mvect_size_, 'local row count exceeds the PSBLAS index range')
  nr = int(block,psb_ipk_)
  if (iam < remainder) nr = nr + 1
  first = iam*block + min(int(iam,psb_lpk_),remainder) + 1

  call psb_cdall(ctxt,desc,info,nl=nr)
  call check(info, 'allocate descriptor')
  call psb_cdasb(desc,info)
  call check(info, 'assemble descriptor')
  allocate(original(nr,n), r(n,n), root_r(n,n), gram(n,n), stat=info)
  if (info /= 0) call check(psb_err_alloc_dealloc_, 'allocate benchmark arrays')

  ! Mix neighboring columns of a cosine basis to obtain reproducible,
  ! full-rank input with nonorthogonal columns on any block partition.
  do j = 1, n
    do i = 1, nr
      position = pi*(real(first+i-1,psb_dpk_)-0.5_psb_dpk_)/real(m,psb_dpk_)
      original(i,j) = cos((j-1)*position)
      if (j > 1) original(i,j) = original(i,j) + 0.25_psb_dpk_*cos((j-2)*position)
    end do
  end do
  call x%bld(original)
  call x%set_asb()
  call psb_barrier(ctxt)
  setup_time = psb_wtime() - t0
  call psb_amx(ctxt,setup_time)

  ! Warm up the QR and its communication path before taking timings.
  r = dzero
  call psb_geqr(x,r,desc,info)
  call check(info, 'warm-up QR')

  total_time = dzero
  min_time = huge(min_time)
  max_time = dzero
  errors = dzero
  tol = 100*epsilon(done)*sqrt(real(m,psb_dpk_))
  do rep = 1, repetitions
    ! QR overwrites x. Restore the original input before each timed call.
    call x%set(original)
    call psb_barrier(ctxt)
    t0 = psb_wtime()
    call psb_geqr(x,r,desc,info)
    elapsed = psb_wtime() - t0
    call check(info, 'timed QR')
    call psb_amx(ctxt,elapsed)
    total_time = total_time + elapsed
    min_time = min(min_time,elapsed)
    max_time = max(max_time,elapsed)
    call validate()
  end do

  matrix_bytes = x%sizeof()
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
    write(psb_out_unit,'("Number of processes         : ",i12)') np
    write(psb_out_unit,'("Number of threads on root   : ",i12)') nth
    write(psb_out_unit,'("Total number of tasks       : ",i12)') tasks
    write(psb_out_unit,'("Global rows                 : ",i12)') m
    write(psb_out_unit,'("Columns                     : ",i12)') n
    write(psb_out_unit,'("Timed factorizations        : ",i12)') repetitions
    write(psb_out_unit,'("Multivector memory (bytes)  : ",i12)') matrix_bytes
    write(psb_out_unit,'("Descriptor memory (bytes)   : ",i12)') desc_bytes
    write(psb_out_unit,'("Setup time (s)              : ",es12.5)') setup_time
    write(psb_out_unit,'("Total QR time (s)           : ",es12.5)') total_time
    write(psb_out_unit,'("Mean QR time (ms)           : ",es12.5)') 1000*total_time/repetitions
    write(psb_out_unit,'("Min/max QR time (ms)        : ",2es13.5)') 1000*min_time, 1000*max_time
    if (total_time > dzero) &
      write(psb_out_unit,'("Effective thin-QR MFLOP/s   : ",es12.5)') (qr_flops*repetitions/total_time)/1.0e6_psb_dpk_
    write(psb_out_unit,'("Max relative reconstruction : ",es12.5)') errors(1)
    write(psb_out_unit,'("Max orthogonality error     : ",es12.5)') errors(2)
    write(psb_out_unit,'("Max relative lower R entry  : ",es12.5)') errors(3)
    write(psb_out_unit,'("Max relative R disagreement : ",es12.5)') errors(4)
    write(psb_out_unit,'("Accuracy tolerance          : ",es12.5)') tol
    write(psb_out_unit,'(2a)') 'Validation                  : ', trim(merge('PASS','FAIL',passed))
  end if

  call psb_gefree(x,desc,info)
  call check(info, 'free multivector')
  call psb_cdfree(desc,info)
  call check(info, 'free descriptor')
  call psb_exit(ctxt)
  if (.not. passed) stop 1

contains
  subroutine get_parms()
    integer :: status

    if (iam == psb_root_) then
      m = 0
      n = 0
      repetitions = 0
      read(psb_inp_unit,*,iostat=status) m, n, repetitions
      if (status /= 0) then
        write(psb_err_unit,'(a)') 'Input expects global rows, columns, and repetitions.'
        call check(psb_err_invalid_input_, 'read benchmark dimensions')
      end if
      if (n < 1 .or. m < n .or. repetitions < 1) &
        call check(psb_err_invalid_input_, 'require rows >= columns >= 1 and repetitions >= 1')
      if (n > huge(0_psb_mpk_)/n) &
        call check(psb_err_invalid_mvect_size_, 'column count exceeds the QR message size limit')
    end if
    call psb_bcast(ctxt,m)
    call psb_bcast(ctxt,n)
    call psb_bcast(ctxt,repetitions)
  end subroutine get_parms

  subroutine validate()
    real(psb_dpk_) :: sums(2), rscale
    integer(psb_ipk_) :: col

    q = x%get_vect()
    sums(1) = sum((original-matmul(q,r))**2)
    sums(2) = sum(original**2)
    gram = matmul(transpose(q),q)
    call psb_sum(ctxt,sums)
    call psb_sum(ctxt,gram)
    reconstruction = sqrt(sums(1)/sums(2))
    do col = 1, n
      gram(col,col) = gram(col,col) - done
    end do
    orthogonality = norm2(norm2(gram,dim=1))/sqrt(real(n,psb_dpk_))

    root_r = r
    call psb_bcast(ctxt,root_r)
    rscale = max(maxval(abs(root_r)),tiny(done))
    triangularity = dzero
    do col = 1, n-1
      triangularity = max(triangularity,maxval(abs(r(col+1:,col)))/rscale)
    end do
    agreement = maxval(abs(r-root_r))/rscale
    if (.not. all(ieee_is_finite(q)) .or. .not. all(ieee_is_finite(r)) .or. &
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
