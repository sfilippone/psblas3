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
! File: ssylvester_sample.F90
!
! Rank-1 Sylvester equation for a steady advection-diffusion-reaction PDE.
! A*X + X*B = u*v^T. A acts on x (2D) or x and y (3D), and B contains
! the transpose of the operator on the last axis. All PDE data are real.
! Run with a .inp file path, or use psb_sylvester2d.inp from the runs directory.
! Grid and source data are given in axis order. Reaction, inner solver and
! preconditioner records contain a pair of values in A, B order.
! The inner tolerance, iteration and restart limits and BJAC options are shared.
program psb_ssylvester_sample
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use psb_base_mod
  use psb_partidx_mod, only : idx2ijk, dist1Didx
  use psb_ext_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod
#endif
  use psb_krylov_mod, only : psb_s_polynomial_krylov_type, psb_s_extended_krylov_type
  use psb_mex_mod, only : psb_gesylvester
  use psb_prec_mod, only : psb_sprec_type
!$ use omp_lib, only : omp_get_num_threads
  implicit none

  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type), target :: desc_a, desc_b
  type(psb_sspmat_type), target :: a, b
  type(psb_s_vect_type), target :: u, v
  type(psb_sprec_type), target :: prec_a, prec_b
  type(psb_s_polynomial_krylov_type) :: space_a, space_b
  type(psb_s_extended_krylov_type) :: extended_a, extended_b
  real(psb_spk_), allocatable :: y(:,:)

  ! Support for multiple matrix formats
  type(psb_s_csr_sparse_mat), target  :: acsr
  type(psb_s_csc_sparse_mat), target  :: acsc
  type(psb_s_coo_sparse_mat), target  :: acoo
  type(psb_s_hll_sparse_mat), target  :: ahll
  type(psb_s_ell_sparse_mat), target  :: aell
  type(psb_s_dia_sparse_mat), target  :: adia
  type(psb_s_hdia_sparse_mat), target :: ahdia
  type(psb_s_dns_sparse_mat), target  :: adns
  type(psb_i_base_vect_type), target        :: ivect
  type(psb_s_base_vect_type), target      :: dvect
  class(psb_s_base_sparse_mat), pointer     :: amold
  class(psb_i_base_vect_type), pointer        :: imold => ivect
  class(psb_s_base_vect_type), pointer      :: vmold => dvect
#if defined(PSB_HAVE_CUDA)
  type(psb_s_cuda_hlg_sparse_mat), target   :: ahlg
  type(psb_s_cuda_csrg_sparse_mat), target  :: acsrg
  type(psb_s_cuda_elg_sparse_mat), target   :: aelg
  type(psb_s_cuda_hdiag_sparse_mat), target :: ahdiag
  type(psb_i_vect_cuda), target               :: ivgpu
  type(psb_s_vect_cuda), target             :: dvgpu
#endif

  integer(psb_ipk_) :: d = 0, points(3) = 1, maxit = 500, trace = 0
  integer(psb_ipk_) :: node(3) = 1
  real(psb_spk_) :: length(3) = 0, nu(3) = 0, alpha(2) = 0, velocity(3) = 0
  real(psb_spk_) :: center(3) = 0, sigma(3) = 0, tol = 1.0e-4_psb_spk_
  character(16) :: rhs = 'gaussian'
  character(16) :: afmt = ''
  character(16) :: basis = 'POLYNOMIAL', solver(2) = 'AUTO', ptype(2) = 'DIAG'
  integer(psb_ipk_) :: inner_maxit = 1000, inner_restart = 10
  real(psb_spk_) :: inner_tol = sqrt(epsilon(1.0_psb_spk_))
  type ainvparms
    character(16) :: alg = 'ILU', ilu_alg = 'NONE', ilut_scale = 'NONE', orth_alg = 'LLK'
    integer(psb_ipk_) :: fill = 0, inv_fill = 1
    real(psb_spk_) :: thresh = 0.1_psb_spk_, inv_thresh = 0.1_psb_spk_
  end type ainvparms
  type(ainvparms) :: parms

  integer(psb_mpk_) :: me, np
  integer(psb_ipk_) :: info, solve_info, iter, axis, side, nth, basis_dim(2)
  integer(psb_epk_) :: matsize(2), descsize(2), fsize(2), vsize(2), ysize, ntasks, precsize(2)
  integer(psb_lpk_) :: n, m, stride(3)
  real(psb_dpk_) :: t1, tcreate, tsolve, tprec(2)
  real(psb_spk_) :: h(3), diffusion, advection, sub(3), diag(3), sup(3), residual
  logical :: upwind(3), symmetric(2), extended, positive_prec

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

  !
  !  Select matrix and matching vector formats
  !
   select case (psb_toupper(afmt))
#ifdef PSB_HAVE_CUDA
    case("HLG")
      amold => ahlg
      vmold => dvgpu
      imold => ivgpu
    case("CSRG")
      amold => acsrg
      vmold => dvgpu
      imold => ivgpu
    case("HDIAG")
      amold => ahdiag
      vmold => dvgpu
      imold => ivgpu
    case("ELG")
      amold => aelg
      vmold => dvgpu
      imold => ivgpu
#endif
    case("CSR")
      amold => acsr
      vmold => dvect
      imold => ivect
    case("HLL")
      amold => ahll
      vmold => dvect
      imold => ivect
    case("ELL")
      amold => aell
      vmold => dvect
      imold => ivect
    case("CSC")
      amold => acsc
      vmold => dvect
      imold => ivect
    case("COO")
      amold => acoo
      vmold => dvect
      imold => ivect
    case("DIA")
      amold => adia
      vmold => dvect
      imold => ivect
    case("HDIA")
      amold => ahdia
      vmold => dvect
      imold => ivect
    case("ADNS","DNS")
      amold => adns
      vmold => dvect
      imold => ivect
    case default
#ifdef PSB_HAVE_CUDA
      amold => ahlg
      vmold => dvgpu
      imold => ivgpu
#else
      amold => acsr
      vmold => dvect
      imold => ivect
#endif
   end select
#if defined(PSB_HAVE_CUDA)
   !
   ! BEWARE: if you have NGPUS  per node, the default is to
   ! attach to mod(IAM,NGPUS)
   !
  call psb_cuda_init(ctxt)
#endif

  ! The first index varies fastest. The last axis starts a separate grid.
  n = points(1)
  m = points(d)
  stride = 1
  if (d == 3) then
    if (n > huge(n)/points(2)) call check(psb_err_invalid_input_, 'grid size exceeds the global index range')
    stride(2) = n
    n = n*points(2)
  end if

  do axis = 1, d
    h(axis) = length(axis) / (real(points(axis),kind=psb_spk_) + 1)
    call check(merge(psb_success_,psb_err_invalid_input_,h(axis) > 0), 'grid spacing')
    diffusion = (nu(axis)/h(axis))/h(axis)
    advection = velocity(axis)/h(axis)
    upwind(axis) = abs(velocity(axis))*h(axis) > 2*nu(axis)
    sub(axis) = -diffusion - advection/2
    diag(axis) = 2*diffusion
    sup(axis) = -diffusion + advection/2
    if (upwind(axis)) then
      sub(axis) = -diffusion - max(advection,0.0_psb_spk_)
      diag(axis) = 2*diffusion + abs(advection)
      sup(axis) = -diffusion + min(advection,0.0_psb_spk_)
    end if
  end do
  call check(merge(psb_success_,psb_err_invalid_input_, &
    all(ieee_is_finite(sub(1:d))) .and. all(ieee_is_finite(sup(1:d))) .and. &
    all(ieee_is_finite([sum(diag(1:d-1)),diag(d)]+alpha))), 'stencil coefficients')

  symmetric(1) = all(velocity(1:d-1) == 0)
  symmetric(2) = velocity(d) == 0
  extended = (basis == 'EXTENDED')
  if (extended) then
    if (.not. ieee_is_finite(inner_tol) .or. inner_tol <= 0 .or. inner_tol > 1 .or. &
        inner_maxit < 1 .or. inner_restart < 1) &
      call check(psb_err_invalid_input_, 'require 0 < inner tolerance <= 1 and positive iteration and restart limits')

    do side = 1, 2
      select case (ptype(side))
      case ('NONE','NOPREC','DIAG','BJAC')
      case default
        call check(psb_err_invalid_input_, 'preconditioner must be NONE, DIAG or BJAC')
      end select
      positive_prec = (ptype(side) /= 'BJAC')
      if (solver(side) == 'AUTO') solver(side) = trim(merge('FCG  ','GMRES',symmetric(side) .and. positive_prec))
      select case (solver(side))
      case ('CG','FCG','SSTEPCG','MINRES','PMINRES')
        if (.not. symmetric(side) .or. .not. positive_prec) &
          call check(psb_err_invalid_input_, 'selected inner solver requires zero velocity and NONE or DIAG')
      case ('GMRES','RGMRES','GCR','CGS','BICG','BICGSTAB','BICGSTABL')
      case default
        call check(psb_err_invalid_input_, 'unknown inner solver: '//trim(solver(side)))
      end select
    end do
  end if

  call psb_barrier(ctxt)
  t1 = psb_wtime()
  call assemble(a, desc_a, u, n, 1_psb_ipk_, d-1, alpha(1))
  call assemble(b, desc_b, v, m, d, d, alpha(2))
#if defined(PSB_HAVE_CUDA)
  ! HLG uses the host HLL data for transpose products. The extended
  ! projection also applies A^H when A is nonsymmetric.
  if (associated(amold,ahlg)) then
    if (b%is_dev()) call b%sync()
    if (extended .and. .not. symmetric(1) .and. a%is_dev()) call a%sync()
  end if
#endif
  call psb_barrier(ctxt)
  tcreate = psb_wtime() - t1
  call psb_amx(ctxt,tcreate)
  if (me == psb_root_) then
    write(psb_out_unit,'(a,i0,a,3(1x,i0))') 'Dimension: ', d, ', points per axis:', points(1:d)
    do axis = 1, d
      write(psb_out_unit,'(a,i0,2a)') 'Axis ', axis, ': ', trim(merge('upwind ', 'central', upwind(axis)))
    end do
    write(psb_out_unit,'(2a)') 'Source: ', trim(rhs)
    write(psb_out_unit,'(2a)') 'Krylov basis: ', trim(basis)
    if (.not. extended) then
      write(psb_out_unit,'(2a)') 'Basis for A: ', trim(merge('Lanczos', 'Arnoldi', symmetric(1)))
      write(psb_out_unit,'(2a)') 'Basis for B^T: ', trim(merge('Lanczos', 'Arnoldi', symmetric(2)))
    end if
  end if

  if (extended) then
    if (me == psb_root_) then
      write(psb_out_unit,'(4a)') 'Inner solvers for A and B^T: ', trim(solver(1)), ', ', trim(solver(2))
      write(psb_out_unit,'(a,es12.5)') 'Inner relative tolerance: ', inner_tol
      write(psb_out_unit,'(a,i0,a,i0)') 'Inner iteration limit: ', inner_maxit, ', restart: ', inner_restart
    end if
    call build_prec(a, desc_a, prec_a, ptype(1), 'A', tprec(1))
    call build_prec(b, desc_b, prec_b, ptype(2), 'B', tprec(2))
  end if

  call psb_barrier(ctxt)
  t1 = psb_wtime()
  ! All entries are real even in the complex tests. B^H = B^T also lets
  ! symmetric inner solvers apply the original operator at zero velocity.
  if (extended) then
    call psb_gesylvester(extended_a, extended_b, a, desc_a, u, b, desc_b, v, prec_a, prec_b, y, maxit, tol, &
      trace=trace, issym_a=symmetric(1), issym_b=symmetric(2), info=solve_info, iter=iter, err=residual, &
      adjoint=.true., solver_a=solver(1), solver_b=solver(2), inner_tol=inner_tol, inner_maxit=inner_maxit, &
      inner_restart=inner_restart)
  else
    call psb_gesylvester(space_a, space_b, a, desc_a, u, b, desc_b, v, y, maxit, tol, trace=trace, &
      issym_a=symmetric(1), issym_b=symmetric(2), info=solve_info, iter=iter, err=residual, adjoint=.true.)
  end if
  if (solve_info /= -1) call check(solve_info, 'Sylvester solve')
  ! psb_gesylvester solves for -u*v^T. Recover the positive source by linearity.
  y = -y
  call psb_barrier(ctxt)
  tsolve = psb_wtime() - t1
  call psb_amx(ctxt,tsolve)

  matsize = [a%sizeof(), b%sizeof()]
  descsize = [desc_a%sizeof(), desc_b%sizeof()]
  fsize = [u%sizeof(), v%sizeof()]
  if (extended) then
    vsize = [extended_a%V%sizeof(), extended_b%V%sizeof()]
    basis_dim = [extended_a%size, extended_b%size]
    precsize(1) = prec_a%sizeof(global=.true.)
    precsize(2) = prec_b%sizeof(global=.true.)
  else
    vsize = [space_a%V%sizeof(), space_b%V%sizeof()]
    basis_dim = [space_a%size, space_b%size]
  end if
  ysize = 0
  if (allocated(y)) ysize = size(y,kind=psb_epk_) * (storage_size(y,kind=psb_epk_)/8)
  ntasks = nth
  call psb_sum(ctxt,matsize)
  call psb_sum(ctxt,descsize)
  call psb_sum(ctxt,fsize)
  call psb_sum(ctxt,vsize)
  call psb_sum(ctxt,ysize)
  call psb_sum(ctxt,ntasks)

  if (me == psb_root_) then
    write(psb_out_unit,'()')
    write(psb_out_unit,'("Number of processes             : ",i12)') np
    write(psb_out_unit,'("Number of threads on root       : ",i12)') nth
    write(psb_out_unit,'("Total number of tasks           : ",i12)') ntasks
    write(psb_out_unit,'("Matrix orders A and B           : ",2i12)') n, m
    write(psb_out_unit,'("Overall matrix creation time    : ",es12.5)') tcreate
    if (extended) write(psb_out_unit,'("Preconditioner setup A and B (s): ",2es13.5)') tprec
    write(psb_out_unit,'("Time to solve Sylvester equation : ",es12.5)') tsolve
    if (iter > 0) write(psb_out_unit,'("Time per iteration              : ",es12.5)') tsolve/iter
    write(psb_out_unit,'("Number of iterations            : ",i12)') iter
    write(psb_out_unit,'("Basis dimensions A and B^T      : ",2i12)') basis_dim
    write(psb_out_unit,'("Convergence indicator on exit   : ",es12.5)') residual
    write(psb_out_unit,'("Info on exit                    : ",i12)') solve_info
    write(psb_out_unit,'("Total memory for     A and B (B) : ",2i12)') matsize
    if (extended) write(psb_out_unit,'("Total memory for PREC_A/B    (B) : ",2i12)') precsize
    write(psb_out_unit,'("Total memory for DESC_A/B    (B) : ",2i12)') descsize
    write(psb_out_unit,'("Total memory for     u and v (B) : ",2i12)') fsize
    write(psb_out_unit,'("Total memory for both bases  (B) : ",2i12)') vsize
    write(psb_out_unit,'("Total memory for  reduced Y  (B) : ",i12)') ysize
    write(psb_out_unit,'("Storage format for            A  : ",a)') a%get_fmt()
    write(psb_out_unit,'("Storage format for            B  : ",a)') b%get_fmt()
    write(psb_out_unit,'("Storage format for       DESC_A  : ",a)') desc_a%get_fmt()
    write(psb_out_unit,'("Storage format for       DESC_B  : ",a)') desc_b%get_fmt()
    if (solve_info == -1) write(psb_out_unit,'(a)') 'The requested tolerance was not reached.'
  end if

  if (extended) then
    call extended_a%free(info)
    call check(info, 'free extended Krylov space for A')
    call extended_b%free(info)
    call check(info, 'free extended Krylov space for B')
    call prec_a%free_wrk(info)
    call check(info, 'free workspace for preconditioner A')
    call prec_b%free_wrk(info)
    call check(info, 'free workspace for preconditioner B')
    call prec_a%free(info)
    call check(info, 'free preconditioner A')
    call prec_b%free(info)
    call check(info, 'free preconditioner B')
  else
    call space_a%free(info)
    call check(info, 'free polynomial Krylov space for A')
    call space_b%free(info)
    call check(info, 'free polynomial Krylov space for B')
  end if
  call psb_gefree(u, desc_a, info)
  call check(info, 'free source vector u')
  call psb_gefree(v, desc_b, info)
  call check(info, 'free source vector v')
  call psb_spfree(a, desc_a, info)
  call check(info, 'free sparse matrix A')
  call psb_spfree(b, desc_b, info)
  call check(info, 'free sparse matrix B')
  call psb_cdfree(desc_a, info)
  call check(info, 'free descriptor A')
  call psb_cdfree(desc_b, info)
  call check(info, 'free descriptor B')
#if defined(PSB_HAVE_CUDA)
  call psb_cuda_exit()
#endif
  call psb_exit(ctxt)
  if (solve_info /= psb_success_) stop 1

contains
  subroutine get_parms()
    character(1024) :: filename
    character(256) :: message
    integer :: inp_unit, status, npar

    if (me == psb_root_) then
      filename = 'psb_sylvester2d.inp'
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
      if (npar < 9 .or. npar > 26) call check(psb_err_invalid_input_, 'expected 9 to 26 input records')

      read(inp_unit,*,iostat=status,iomsg=message) afmt
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) d
      if (status == 0 .and. d /= 2 .and. d /= 3) call check(psb_err_invalid_input_, 'd must be 2 or 3')
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) points(1:d)
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) length(1:d)
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) nu(1:d)
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) velocity(1:d)
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) alpha
      if (status == 0) read(inp_unit,*,iostat=status,iomsg=message) rhs
      rhs = psb_toupper(rhs)
      if (status == 0) then
        select case (rhs)
        case ('GAUSSIAN')
          read(inp_unit,*,iostat=status,iomsg=message) center(1:d), sigma(1:d)
        case ('NODE')
          read(inp_unit,*,iostat=status,iomsg=message) node(1:d)
        case default
          call check(psb_err_invalid_input_, 'rhs must be gaussian or node')
        end select
      end if
      if (status == 0 .and. npar >= 10) read(inp_unit,*,iostat=status,iomsg=message) maxit
      if (status == 0 .and. npar >= 11) read(inp_unit,*,iostat=status,iomsg=message) tol
      if (status == 0 .and. npar >= 12) read(inp_unit,*,iostat=status,iomsg=message) trace
      if (status == 0 .and. npar >= 13) read(inp_unit,*,iostat=status,iomsg=message) basis
      if (status == 0 .and. npar >= 14) read(inp_unit,*,iostat=status,iomsg=message) solver
      if (status == 0 .and. npar >= 15) read(inp_unit,*,iostat=status,iomsg=message) ptype
      if (status == 0 .and. npar >= 16) read(inp_unit,*,iostat=status,iomsg=message) inner_tol
      if (status == 0 .and. npar >= 17) read(inp_unit,*,iostat=status,iomsg=message) inner_maxit
      if (status == 0 .and. npar >= 18) read(inp_unit,*,iostat=status,iomsg=message) inner_restart
      if (status == 0 .and. npar >= 19) read(inp_unit,*,iostat=status,iomsg=message) parms%alg
      if (status == 0 .and. npar >= 20) read(inp_unit,*,iostat=status,iomsg=message) parms%ilu_alg
      if (status == 0 .and. npar >= 21) read(inp_unit,*,iostat=status,iomsg=message) parms%ilut_scale
      if (status == 0 .and. npar >= 22) read(inp_unit,*,iostat=status,iomsg=message) parms%fill
      if (status == 0 .and. npar >= 23) read(inp_unit,*,iostat=status,iomsg=message) parms%inv_fill
      if (status == 0 .and. npar >= 24) read(inp_unit,*,iostat=status,iomsg=message) parms%thresh
      if (status == 0 .and. npar >= 25) read(inp_unit,*,iostat=status,iomsg=message) parms%inv_thresh
      if (status == 0 .and. npar >= 26) read(inp_unit,*,iostat=status,iomsg=message) parms%orth_alg
      close(inp_unit)
      if (status /= 0) then
        write(psb_err_unit,'(4a)') 'Could not read file ', trim(filename), ': ', trim(message)
        call check(psb_err_invalid_input_, 'read input parameters')
      end if
      afmt = psb_toupper(afmt)
      basis = psb_toupper(basis)
      do side = 1, 2
        solver(side) = psb_toupper(solver(side))
        ptype(side) = psb_toupper(ptype(side))
      end do
      parms%alg = psb_toupper(parms%alg)
      parms%ilu_alg = psb_toupper(parms%ilu_alg)
      parms%ilut_scale = psb_toupper(parms%ilut_scale)
      parms%orth_alg = psb_toupper(parms%orth_alg)
      if (len_trim(afmt) == 0) call check(psb_err_invalid_input_, 'matrix format must be specified')
      if (any(points(1:d) < 1) .or. maxit < 1 .or. trace < 0) &
        call check(psb_err_invalid_input_, 'grid sizes and maxit must be positive, and trace nonnegative')
      if (.not. all(ieee_is_finite([length,nu,alpha,tol,velocity(1:d)]))) &
        call check(psb_err_invalid_input_, 'PDE and solver parameters must be finite')
      if (any(length(1:d) <= 0) .or. any(nu(1:d) <= 0) .or. any(alpha < 0) .or. tol <= 0) &
        call check(psb_err_invalid_input_, 'length, nu and tol must be positive, and alpha nonnegative')
      if (basis /= 'POLYNOMIAL' .and. basis /= 'EXTENDED') &
        call check(psb_err_invalid_input_, 'basis must be POLYNOMIAL or EXTENDED')
      if (basis == 'EXTENDED' .and. any(ptype == 'BJAC')) then
        select case (psb_toupper(parms%alg))
        case ('ILU','ILUT','INVK','INVT','AINV')
        case default
          call check(psb_err_invalid_input_, 'BJAC subsolver must be ILU, ILUT, INVK, INVT or AINV')
        end select
        if (min(parms%fill,parms%inv_fill) < 0 .or. min(parms%thresh,parms%inv_thresh) < 0 .or. &
            .not. all(ieee_is_finite([parms%thresh,parms%inv_thresh]))) &
          call check(psb_err_invalid_input_, 'BJAC fill levels and drop thresholds must be nonnegative and finite')
      end if

      select case (rhs)
      case ('GAUSSIAN')
        if (.not. all(ieee_is_finite([sigma,center(1:d)]))) &
          call check(psb_err_invalid_input_, 'Gaussian parameters must be finite')
        if (any(sigma(1:d) <= 0) .or. any(center(1:d) <= 0) .or. any(center(1:d) >= length(1:d))) &
          call check(psb_err_invalid_input_, 'sigma must be positive and the center inside the domain')
      case ('NODE')
        if (any(node(1:d) < 1) .or. any(node(1:d) > points(1:d))) &
          call check(psb_err_invalid_input_, 'source node must be an interior grid index')
      case default
        call check(psb_err_invalid_input_, 'rhs must be gaussian or node')
      end select
    end if

    call psb_bcast(ctxt,afmt)
    call psb_bcast(ctxt,d)
    call psb_bcast(ctxt,points)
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
    call psb_bcast(ctxt,basis)
    do side = 1, 2
      call psb_bcast(ctxt,solver(side))
      call psb_bcast(ctxt,ptype(side))
    end do
    call psb_bcast(ctxt,inner_tol)
    call psb_bcast(ctxt,inner_maxit)
    call psb_bcast(ctxt,inner_restart)
    call psb_bcast(ctxt,parms%alg)
    call psb_bcast(ctxt,parms%ilu_alg)
    call psb_bcast(ctxt,parms%ilut_scale)
    call psb_bcast(ctxt,parms%fill)
    call psb_bcast(ctxt,parms%inv_fill)
    call psb_bcast(ctxt,parms%thresh)
    call psb_bcast(ctxt,parms%inv_thresh)
    call psb_bcast(ctxt,parms%orth_alg)
  end subroutine get_parms

  subroutine assemble(mat, desc, f, order, first, last, shift)
    type(psb_sspmat_type), intent(inout) :: mat
    type(psb_desc_type), intent(inout) :: desc
    type(psb_s_vect_type), intent(inout) :: f
    integer(psb_lpk_), intent(in) :: order
    integer(psb_ipk_), intent(in) :: first, last
    real(psb_spk_), intent(in) :: shift
    integer(psb_lpk_), allocatable :: rows(:)
    integer(psb_ipk_), allocatable :: bounds(:)
    integer(psb_lpk_) :: row(5), col(5), p, local_size
    integer(psb_ipk_) :: nlocal, entry, axis, grid(3), r, status, width
    integer(psb_ipk_) :: lower(2), upper(2), i, j
    integer(psb_mpk_) :: dims(2), coords(2), dims_info
    real(psb_spk_) :: value(5), source(1)
    real(psb_spk_) :: offset(3)

    width = 2*(last-first+1)+1
    dims = 1
#if !defined(PSB_SERIAL_MPI)
    if (first < last) then
      dims = 0
      call mpi_dims_create(np, 2_psb_mpk_, dims, dims_info)
      call check(int(dims_info,psb_ipk_), 'create MPI process grid')
      if (points(1) < points(2)) dims = dims(2:1:-1)
    end if
#endif
    if (first == last .or. np == 1 .or. any(dims > points(1:2))) then
      ! A one-dimensional factor uses contiguous rows.
      local_size = order/np
      if (me < mod(order,int(np,psb_lpk_))) local_size = local_size+1
      if (local_size > huge(nlocal)/width) &
        call check(psb_err_invalid_input_, 'local stencil exceeds the local index range')
      nlocal = int(local_size,psb_ipk_)
      call psb_cdall(ctxt,desc,status,nl=nlocal)
    else
      ! In 3D the left factor acts on the x-y grid.
      call idx2ijk(coords, me, dims, base=0_psb_mpk_)
      allocate(bounds(0:maxval(dims)), stat=status)
      if (status /= 0) call check(psb_err_alloc_dealloc_, 'allocate axis bounds')
      do axis = 1, 2
        call dist1Didx(bounds(0:dims(axis)), points(axis), int(dims(axis),psb_ipk_))
        lower(axis) = bounds(coords(axis))
        upper(axis) = bounds(coords(axis)+1)-1
      end do
      local_size = product(int(upper-lower+1,psb_lpk_))
      if (local_size > huge(nlocal)/width) &
        call check(psb_err_invalid_input_, 'local stencil exceeds the local index range')
      nlocal = int(local_size,psb_ipk_)
      allocate(rows(nlocal), stat=status)
      if (status /= 0) call check(psb_err_alloc_dealloc_, 'allocate local row indices')
      r = 0
      do j = lower(2), upper(2)
        do i = lower(1), upper(1)
          r = r+1
          rows(r) = i+(j-1)*stride(2)
        end do
      end do
      call psb_cdall(ctxt,desc,status,vl=rows)
    end if
    call check(status, 'allocate descriptor')
    rows = desc%get_global_indices()
    call psb_spall(mat,desc,status,nnz=width*nlocal)
    call check(status, 'allocate sparse matrix')
    call psb_geall(f,desc,status)
    call check(status, 'allocate source vector')

    do r = 1, size(rows,kind=psb_ipk_)
      p = rows(r)
      row = p
      entry = 1
      col(entry) = p
      value(entry) = sum(diag(first:last)) + shift
      do axis = first, last
        grid(axis) = int(mod((p-1)/stride(axis),int(points(axis),psb_lpk_)),psb_ipk_) + 1
        ! Omit Dirichlet boundary neighbors. On the final axis interchange
        ! the two off-diagonals to assemble B = D_d^T + alpha_R I directly.
        if (grid(axis) > 1) then
          entry = entry+1
          col(entry) = p-stride(axis)
          value(entry) = merge(sup(axis),sub(axis),axis == d)
        end if
        if (grid(axis) < points(axis)) then
          entry = entry+1
          col(entry) = p+stride(axis)
          value(entry) = merge(sub(axis),sup(axis),axis == d)
        end if
      end do
      call psb_spins(entry,row,col,value,mat,desc,status)
      call check(status, 'insert stencil row')

      if (rhs == 'GAUSSIAN') then
        offset(first:last) = (real(grid(first:last),kind=psb_spk_)*h(first:last) - center(first:last)) &
          / sigma(first:last)
        source = exp(-sum(offset(first:last)**2))
      else
        source = szero
        if (all(grid(first:last) == node(first:last))) source = sone
      end if
      call psb_geins(1,row(1:1),source,f,desc,status)
      call check(status, 'insert source entry')
    end do

    call psb_cdasb(desc,status,mold=imold)
    call check(status, 'assemble descriptor')
    call psb_spasb(mat,desc,status,mold=amold)
    call check(status, 'assemble sparse matrix')
    call psb_geasb(f,desc,status,mold=vmold)
    call check(status, 'assemble source vector')
  end subroutine assemble

  subroutine build_prec(mat, desc, prec, ptype, name, tprec)
    type(psb_sspmat_type), intent(inout) :: mat
    type(psb_desc_type), intent(inout) :: desc
    type(psb_sprec_type), intent(inout) :: prec
    character(*), intent(in) :: ptype, name
    real(psb_dpk_), intent(out) :: tprec
    real(psb_dpk_) :: t1
    integer(psb_ipk_) :: info

    if (me == psb_root_) write(psb_out_unit,'(4a)') 'Preconditioner for ', name, ': ', trim(ptype)
    call prec%init(ctxt,ptype,info)
    call check(info, 'initialize preconditioner')

    ! Set the options for the BJAC preconditioner.
    if (psb_toupper(ptype) == 'BJAC') then
      call prec%set('sub_solve', parms%alg, info)
      call check(info, 'set BJAC subsolver')
      select case (psb_toupper(parms%alg))
      case ('ILU')
        call prec%set('sub_fillin', parms%fill, info)
        if (info == psb_success_) call prec%set('ilu_alg', parms%ilu_alg, info)
      case ('ILUT')
        call prec%set('sub_fillin', parms%fill, info)
        if (info == psb_success_) call prec%set('sub_iluthrs', parms%thresh, info)
        if (info == psb_success_) call prec%set('ilut_scale', parms%ilut_scale, info)
      case ('AINV')
        call prec%set('inv_thresh', parms%inv_thresh, info)
        if (info == psb_success_) call prec%set('inv_fillin', parms%inv_fill, info)
        if (info == psb_success_) call prec%set('ilut_scale', parms%ilut_scale, info)
        if (info == psb_success_) call prec%set('ainv_alg', parms%orth_alg, info)
      case ('INVK')
        call prec%set('sub_fillin', parms%fill, info)
        if (info == psb_success_) call prec%set('inv_fillin', parms%inv_fill, info)
        if (info == psb_success_) call prec%set('ilut_scale', parms%ilut_scale, info)
      case ('INVT')
        call prec%set('sub_fillin', parms%fill, info)
        if (info == psb_success_) call prec%set('inv_fillin', parms%inv_fill, info)
        if (info == psb_success_) call prec%set('sub_iluthrs', parms%thresh, info)
        if (info == psb_success_) call prec%set('inv_thresh', parms%inv_thresh, info)
        if (info == psb_success_) call prec%set('ilut_scale', parms%ilut_scale, info)
      end select
      call check(info, 'set BJAC options')
    end if

    call psb_barrier(ctxt)
    t1 = psb_wtime()
    call prec%build(mat,desc,info,amold=amold,vmold=vmold,imold=imold)
    call check(info, 'build preconditioner')
    tprec = psb_wtime() - t1
    call psb_amx(ctxt,tprec)
    call prec%descr(info)
    call check(info, 'describe preconditioner')
    call prec%allocate_wrk(info,vmold=vmold,desc=desc)
    call check(info, 'allocate preconditioner workspace')
  end subroutine build_prec

  subroutine check(status,operation)
    integer(psb_ipk_), intent(in) :: status
    character(*), intent(in) :: operation
    if (status == psb_success_) return
    write(psb_err_unit,'(a,i0,3a,i0)') 'Rank ', me, ': ', operation, ' failed with status ', status
    call psb_abort(ctxt)
    stop 1
  end subroutine check
end program psb_ssylvester_sample
