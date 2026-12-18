! Rank-1 Lyapunov equation for a distributed advection-diffusion-reaction stencil.
! Run with a .inp file path, or use psb_lyapunov2d.inp from the runs directory.
program psb_clyapunov_sample
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod
  use psb_krylov_mod, only : psb_c_polynomial_krylov_type
  use psb_mex_mod, only : psb_gelyapunov
!$ use omp_lib, only : omp_get_num_threads
  implicit none

  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type), target :: desc
  type(psb_cspmat_type), target :: a
  type(psb_c_vect_type), target :: c
  type(psb_c_polynomial_krylov_type) :: space
  complex(psb_spk_), allocatable :: y(:,:)

  integer(psb_ipk_) :: d = 0, m = 0, maxit = 500, trace = 0
  integer(psb_ipk_) :: node(3) = 1
  real(psb_spk_) :: length = 0, nu = 0, alpha = 0, velocity(3) = 0
  real(psb_spk_) :: center(3) = 0, sigma = 0, tol = 1.0e-4_psb_spk_
  character(16) :: rhs = 'gaussian'
  character(16) :: afmt = ''

  integer(psb_mpk_) :: me, np
  integer(psb_ipk_) :: info, solve_info, iter, axis, nth
  integer(psb_lpk_) :: n, stride(3)
  real(psb_dpk_) :: t1, tcreate, tsolve
  real(psb_spk_) :: h, diffusion, advection, sub(3), diag(3), sup(3), residual
  logical :: upwind(3), symmetric

  call psb_init(ctxt)
  call psb_info(ctxt, me, np)
  if (me < 0) stop 1
  nth = 1
!$omp parallel shared(nth)
!$omp master
!$ nth = omp_get_num_threads()
!$omp end master
!$omp end parallel
  call get_parms()

  n = 1
  do axis = 1, d
    if (n > huge(n)/m) call check(psb_err_invalid_input_, 'grid size exceeds the global index range')
    stride(axis) = n
    n = n*m
  end do

  h = length / (real(m,kind=psb_spk_) + 1)
  call check(merge(psb_success_,psb_err_invalid_input_,h > 0), 'grid spacing')
  diffusion = (nu/h)/h
  do axis = 1, d
    advection = velocity(axis)/h
    upwind(axis) = abs(advection)/2 > diffusion
    sub(axis) = diffusion + advection/2
    diag(axis) = -2*diffusion
    sup(axis) = diffusion - advection/2
    if (upwind(axis)) then
      sub(axis) = diffusion + max(advection,0.0_psb_spk_)
      diag(axis) = -2*diffusion - abs(advection)
      sup(axis) = diffusion - min(advection,0.0_psb_spk_)
    end if
  end do
  call check(merge(psb_success_,psb_err_invalid_input_, &
    all(ieee_is_finite(sub(1:d))) .and. all(ieee_is_finite(sup(1:d))) .and. &
    ieee_is_finite(sum(diag(1:d))-alpha)), 'stencil coefficients')

  symmetric = all(velocity(1:d) == 0)
  call psb_barrier(ctxt)
  t1 = psb_wtime()
  call assemble()
  call psb_barrier(ctxt)
  tcreate = psb_wtime() - t1
  call psb_amx(ctxt,tcreate)
  if (me == psb_root_) then
    write(psb_out_unit,'(a,i0,a,i0)') 'Dimension: ', d, ', points per axis: ', m
    do axis = 1, d
      write(psb_out_unit,'(a,i0,2a)') 'Axis ', axis, ': ', trim(merge('upwind ', 'central', upwind(axis)))
    end do
    write(psb_out_unit,'(2a)') 'Krylov basis: ', trim(merge('Lanczos', 'Arnoldi', symmetric))
  end if

  call psb_barrier(ctxt)
  t1 = psb_wtime()
  call psb_gelyapunov(space, a, desc, c, y, maxit, tol, trace=trace, issym=symmetric, &
    info=solve_info, iter=iter, err=residual)
  if (solve_info /= -1) call check(solve_info, 'Lyapunov solve')
  call psb_barrier(ctxt)
  tsolve = psb_wtime() - t1
  call psb_amx(ctxt,tsolve)
  call print_performance()

  call space%free(info)
  call check(info, 'free Krylov space')
  call psb_gefree(c, desc, info)
  call check(info, 'free sensor vector')
  call psb_spfree(a, desc, info)
  call check(info, 'free sparse matrix')
  call psb_cdfree(desc, info)
  call check(info, 'free descriptor')
  call psb_exit(ctxt)
  if (solve_info /= psb_success_) stop 1

contains
  subroutine get_parms()
    character(1024) :: filename
    character(256) :: message
    integer :: inp_unit, status, npar

    if (me == psb_root_) then
      filename = 'psb_lyapunov2d.inp'
      if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=status)
        call check(merge(psb_success_,psb_err_invalid_input_,status == 0), 'input file argument')
      end if
      open(newunit=inp_unit,file=filename,status='old',action='read',iostat=status,iomsg=message)
      if (status /= 0) then
        write(psb_err_unit,'(4a)') 'Could not open file ', trim(filename), ': ', trim(message)
        call check(psb_err_invalid_input_, 'open input file')
      end if
      write(psb_out_unit,'(3a)') 'Opened file ', trim(filename), ' for input'

      ! Like pdegen, the first record counts the following positional records.
      npar = 0
      read(inp_unit,*,iostat=status,iomsg=message) npar
      if (status /= 0) call check(psb_err_invalid_input_, 'input record count: '//trim(message))
      if (npar < 9 .or. npar > 12) call check(psb_err_invalid_input_, 'expected 9 to 12 input records')

      read(inp_unit,*,iostat=status,iomsg=message) afmt
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) d
      if (status == 0 .and. d /= 2 .and. d /= 3) call check(psb_err_invalid_input_, 'd must be 2 or 3')
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) m
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) length
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) nu
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) velocity(1:d)
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) alpha
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) rhs
      rhs = psb_toupper(rhs)
      if (status == 0) then
        select case (rhs)
        case ('GAUSSIAN')
          read(inp_unit,*,iostat=status,iomsg=message) center(1:d), sigma
        case ('NODE')
          read(inp_unit,*,iostat=status,iomsg=message) node(1:d)
        case default
          call check(psb_err_invalid_input_, 'rhs must be gaussian or node')
        end select
      end if
      if (status == 0 .and. npar >= 10) read(inp_unit,*,iostat=status,iomsg=message) maxit
      if (status == 0 .and. npar >= 11) read(inp_unit,*,iostat=status,iomsg=message) tol
      if (status == 0 .and. npar >= 12) read(inp_unit,*,iostat=status,iomsg=message) trace
      close(inp_unit)
      if (status /= 0) then
        write(psb_err_unit,'(4a)') 'Could not read file ', trim(filename), ': ', trim(message)
        call check(psb_err_invalid_input_, 'read input parameters')
      end if
      afmt = psb_toupper(afmt)
      call validate_input()
    end if

    call psb_bcast(ctxt,afmt)
    call psb_bcast(ctxt,d)
    call psb_bcast(ctxt,m)
    call psb_bcast(ctxt,length)
    call psb_bcast(ctxt,nu)
    call psb_bcast(ctxt,velocity)
    call psb_bcast(ctxt,alpha)
    call psb_bcast(ctxt,rhs)
    call psb_bcast(ctxt,center)
    call psb_bcast(ctxt,sigma)
    call psb_bcast(ctxt,node)
    call psb_bcast(ctxt,maxit)
    call psb_bcast(ctxt,tol)
    call psb_bcast(ctxt,trace)
  end subroutine get_parms

  subroutine validate_input()
    if (len_trim(afmt) == 0) call check(psb_err_invalid_input_, 'matrix format must be specified')
    if (m < 1 .or. maxit < 1 .or. trace < 0) &
      call check(psb_err_invalid_input_, 'm and maxit must be positive, and trace nonnegative')
    if (.not. all(ieee_is_finite([length,nu,alpha,tol,velocity(1:d)]))) &
      call check(psb_err_invalid_input_, 'PDE and solver parameters must be finite')
    if (length <= 0 .or. nu <= 0 .or. alpha < 0 .or. tol <= 0) &
      call check(psb_err_invalid_input_, 'length, nu and tol must be positive, and alpha nonnegative')

    select case (rhs)
    case ('GAUSSIAN')
      if (.not. all(ieee_is_finite([sigma,center(1:d)]))) &
        call check(psb_err_invalid_input_, 'Gaussian parameters must be finite')
      if (sigma <= 0 .or. any(center(1:d) <= 0) .or. any(center(1:d) >= length)) &
        call check(psb_err_invalid_input_, 'sigma must be positive and the center inside the domain')
    case ('NODE')
      if (any(node(1:d) < 1) .or. any(node(1:d) > m)) &
        call check(psb_err_invalid_input_, 'sensor node must be an interior grid index')
    case default
      call check(psb_err_invalid_input_, 'rhs must be gaussian or node')
    end select
  end subroutine validate_input

  subroutine assemble()
    integer(psb_lpk_), allocatable :: rows(:)
    integer(psb_lpk_) :: row(7), col(7), p, block, remainder
    integer(psb_ipk_) :: nlocal, entry, axis, grid(3), r, status
    complex(psb_spk_) :: value(7), sensor(1)
    real(psb_spk_) :: offset(3)

    ! Consecutive global rows are split into blocks differing by at most one row.
    block = n/np
    remainder = mod(n,int(np,psb_lpk_))
    if (block + 1 > int(huge(nlocal)/(2*d+1),psb_lpk_)) &
      call check(psb_err_invalid_input_, 'local stencil exceeds the local index range')
    nlocal = int(block,psb_ipk_)
    if (me < remainder) nlocal = nlocal+1
    call psb_cdall(ctxt,desc,status,nl=nlocal)
    call check(status, 'allocate descriptor')
    rows = desc%get_global_indices()
    call psb_spall(a,desc,status,nnz=(2*d+1)*nlocal)
    call check(status, 'allocate sparse matrix')
    call psb_geall(c,desc,status)
    call check(status, 'allocate sensor vector')

    do r = 1, size(rows,kind=psb_ipk_)
      p = rows(r)
      row = p
      entry = 1
      col(entry) = p
      value(entry) = sum(diag(1:d)) - alpha
      do axis = 1, d
        grid(axis) = int(mod((p-1)/stride(axis),int(m,psb_lpk_)),psb_ipk_) + 1
        ! Skip neighbors on the homogeneous Dirichlet boundary.
        if (grid(axis) > 1) then
          entry = entry+1
          col(entry) = p-stride(axis)
          value(entry) = sub(axis)
        end if
        if (grid(axis) < m) then
          entry = entry+1
          col(entry) = p+stride(axis)
          value(entry) = sup(axis)
        end if
      end do
      call psb_spins(entry,row,col,value,a,desc,status)
      call check(status, 'insert stencil row')

      if (rhs == 'GAUSSIAN') then
        offset(1:d) = (real(grid(1:d),kind=psb_spk_)*h-center(1:d))/sigma
        sensor = exp(-sum(offset(1:d)**2))
      else
        sensor = czero
        if (all(grid(1:d) == node(1:d))) sensor = cone
      end if
      call psb_geins(1,row(1:1),sensor,c,desc,status)
      call check(status, 'insert sensor entry')
    end do

    call psb_cdasb(desc,status)
    call check(status, 'assemble descriptor')
    call psb_spasb(a,desc,status,afmt=afmt)
    call check(status, 'assemble sparse matrix')
    call psb_geasb(c,desc,status)
    call check(status, 'assemble sensor vector')
  end subroutine assemble

  subroutine print_performance()
    integer(psb_epk_) :: amatsize, descsize, csize, vsize, ysize, ntasks

    amatsize = a%sizeof()
    descsize = desc%sizeof()
    csize = c%sizeof()
    vsize = space%V%sizeof()
    ysize = 0
    if (allocated(y)) ysize = size(y,kind=psb_epk_) * (storage_size(y,kind=psb_epk_)/8)
    ntasks = nth
    call psb_sum(ctxt,amatsize)
    call psb_sum(ctxt,descsize)
    call psb_sum(ctxt,csize)
    call psb_sum(ctxt,vsize)
    call psb_sum(ctxt,ysize)
    call psb_sum(ctxt,ntasks)

    if (me /= psb_root_) return
    write(psb_out_unit,'()')
    write(psb_out_unit,'("Number of processes             : ",i12)') np
    write(psb_out_unit,'("Number of threads on root       : ",i12)') nth
    write(psb_out_unit,'("Total number of tasks           : ",i12)') ntasks
    write(psb_out_unit,'("Matrix size                     : ",i12)') n
    write(psb_out_unit,'("Overall matrix creation time    : ",es12.5)') tcreate
    write(psb_out_unit,'("Time to solve Lyapunov equation  : ",es12.5)') tsolve
    if (iter > 0) write(psb_out_unit,'("Time per iteration              : ",es12.5)') tsolve/iter
    write(psb_out_unit,'("Number of iterations            : ",i12)') iter
    write(psb_out_unit,'("Convergence indicator on exit   : ",es12.5)') residual
    write(psb_out_unit,'("Info on exit                    : ",i12)') solve_info
    write(psb_out_unit,'("Total memory for          A (B)  : ",i12)') amatsize
    write(psb_out_unit,'("Total memory for     DESC_A (B)  : ",i12)') descsize
    write(psb_out_unit,'("Total memory for          c (B)  : ",i12)') csize
    write(psb_out_unit,'("Total memory for    basis V (B)  : ",i12)') vsize
    write(psb_out_unit,'("Total memory for  reduced Y (B)  : ",i12)') ysize
    write(psb_out_unit,'("Storage format for            A  : ",a)') a%get_fmt()
    write(psb_out_unit,'("Storage format for       DESC_A  : ",a)') desc%get_fmt()
    if (solve_info == -1) write(psb_out_unit,'(a)') 'The requested tolerance was not reached.'
  end subroutine print_performance

  subroutine check(status,operation)
    integer(psb_ipk_), intent(in) :: status
    character(*), intent(in) :: operation
    if (status == psb_success_) return
    write(psb_err_unit,'(a,i0,3a,i0)') 'Rank ', me, ': ', operation, ' failed with status ', status
    call psb_abort(ctxt)
    stop 1
  end subroutine check
end program psb_clyapunov_sample
