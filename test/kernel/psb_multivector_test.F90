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
! Test multivector assembly and format conversion, distributed Gram
! products and Cholesky QR on block and replicated distributions.
program psb_multivector_test
  use psb_base_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod, only: psb_cuda_init, psb_cuda_exit, psb_i_vect_cuda, psb_i_multivect_cuda, &
       psb_s_multivect_cuda, psb_d_multivect_cuda, psb_c_multivect_cuda, psb_z_multivect_cuda
#endif
  implicit none
  integer(psb_ipk_), parameter :: nr = 3, n = 3, batch = 137
  type(psb_ctxt_type) :: ctxt
  type(psb_desc_type) :: desc
  integer(psb_mpk_) :: me, np
  integer(psb_ipk_) :: info
  character :: arithmetic

  call psb_init(ctxt)
  call psb_info(ctxt, me, np)
#if defined(PSB_HAVE_CUDA)
  call psb_cuda_init(ctxt)
#endif
  call psb_set_erract_return()
  arithmetic = '-'
  call psb_cdall(ctxt, desc, info, nl=nr)
  call require(info == psb_success_, 'descriptor allocation')
  call psb_cdasb(desc, info)
  call require(info == psb_success_, 'descriptor assembly')

  call test_types()
  call psb_set_vasb_compatible()
  call test_types()
  call psb_clear_vasb_compatible()
  call test_gram_qr()
#if defined(PSB_HAVE_LAPACK)
  call test_qr_errors()
#endif

  call psb_cdfree(desc, info)
  call require(info == psb_success_, 'descriptor release')
  call psb_cdall(ctxt, desc, info, mg=int(nr,psb_lpk_), repl=.true.)
  call require(info == psb_success_, 'replicated descriptor allocation')
  call psb_cdasb(desc, info)
  call require(info == psb_success_, 'replicated descriptor assembly')
  call test_gram_qr()
  call psb_cdfree(desc, info)
  call require(info == psb_success_, 'replicated descriptor release')
  if (np > 1) then
    call test_halo()
    call test_overlap()
  end if
  call psb_barrier(ctxt)
  if (me == psb_root_) write(psb_out_unit,'(a,i0)') 'Multivector tests passed, MPI ranks = ', np
#if defined(PSB_HAVE_CUDA)
  call psb_cuda_exit()
#endif
  call psb_exit(ctxt)
contains
  subroutine test_types()
    call test_i()
#if !defined(PSB_HAVE_CUDA)
    call test_l()
#endif
    call test_s()
    call test_d()
    call test_c()
    call test_z()
  end subroutine

  subroutine test_gram_qr()
    complex(psb_dpk_) :: a(nr,n)
    integer :: trial
#if defined(PSB_HAVE_CUDA)
    type(psb_s_multivect_cuda) :: sgpu
    type(psb_d_multivect_cuda) :: dgpu
    type(psb_c_multivect_cuda) :: cgpu
    type(psb_z_multivect_cuda) :: zgpu
#endif

    ! Each rank has the same row permutation of an upper triangular matrix.
    ! Its off-diagonal entries make the order of shifted R factors matter.
    a(1,:) = [0,0,3]
    a(2,:) = [2,1,-1]
    a(3,:) = [0,2,1]
    a(2,2) = (1,1)
    a(2,3) = (-1,2)
#if defined(PSB_HAVE_LAPACK)
    do trial = 1, 6
      if (trial == 6) then
        ! Full rank, but the first two columns give a singular Gram matrix
        ! in double precision. This case needs the automatic shift for k=3.
        a = zzero
        a(1,1) = 2
        a(1,2) = (2,2)
        a(2,2) = sqrt(epsilon(done))/4
        a(3,3) = 1
      end if
#else
    do trial = 1, 1
#endif
      if (trial /= 6) then
        call test_gram_s(real(a,psb_spk_), trial)
        call test_gram_c(cmplx(a,kind=psb_spk_), trial)
      end if
      call test_gram_d(real(a,psb_dpk_), trial)
      call test_gram_z(a, trial)
#if defined(PSB_HAVE_CUDA)
      if (trial /= 6) then
        call test_gram_s(real(a,psb_spk_), trial, sgpu)
        call test_gram_c(cmplx(a,kind=psb_spk_), trial, cgpu)
      end if
      call test_gram_d(real(a,psb_dpk_), trial, dgpu)
      call test_gram_z(a, trial, zgpu)
#endif
    end do
  end subroutine

#if defined(PSB_HAVE_LAPACK)
  ! Use small dense products independent of the Gram kernel used inside QR.
  subroutine check_qr(a, q, r, trial, eps)
    complex(psb_dpk_), intent(in) :: a(nr,n), q(nr,n), r(n,n)
    integer, intent(in) :: trial
    real(psb_dpk_), intent(in) :: eps
    complex(psb_dpk_) :: gram(n,n), root_r(n,n)
    real(psb_dpk_) :: tol
    integer :: j

    tol = 200*eps
    call require(maxval(abs(matmul(q,r)-a)) <= tol*maxval(abs(a)), 'Cholesky QR reconstruction')
    root_r = r
    call psb_bcast(ctxt, root_r)
    call require(maxval(abs(root_r-r)) <= tol*maxval(abs(r)), 'Cholesky QR replicated R')
    do j = 1, n
      call require(all(r(j+1:n,j) == zzero), 'Cholesky QR upper triangle')
      call require(real(r(j,j)) > 0 .and. aimag(r(j,j)) == 0, 'Cholesky QR positive diagonal')
    end do

    if (trial == 3) then
      ! A single shifted pass gives R^H R = A^H A + s I instead of Q^H Q = I.
      gram = matmul(conjg(transpose(r)),r)/merge(1_psb_mpk_,np,desc%is_repl()) - matmul(conjg(transpose(a)),a)
    else
      gram = matmul(conjg(transpose(q)),q)
      if (.not.desc%is_repl()) call psb_sum(ctxt, gram)
    end if
    do j = 1, n
      gram(j,j) = gram(j,j) - zone
    end do
    if (trial == 3) then
      call require(maxval(abs(gram)) <= tol, 'Cholesky QR explicit shift')
    else
      call require(maxval(abs(gram)) <= tol, 'Cholesky QR orthogonality')
    end if
  end subroutine
#endif

  subroutine test_gram_s(a, trial, mold)
    use psb_s_multivect_mod, only: vector => psb_s_multivect_type, base => psb_s_base_multivect_type
    real(psb_spk_), intent(in) :: a(nr,n)
    integer, intent(in) :: trial
    class(base), intent(in), optional :: mold
    type(vector) :: x, y
    real(psb_spk_) :: gram(n,n-1), expected(n,n-1)
    integer(psb_mpk_) :: copies
#if defined(PSB_HAVE_LAPACK)
    real(psb_spk_) :: r(n,n)
    real(psb_spk_) :: shift
#endif

    arithmetic = 's'
    copies = merge(1_psb_mpk_,np,desc%is_repl())
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'Gram X allocation')
    call psb_geins(nr, [1,2,3]*1_psb_lpk_, a, x, desc, info, local=.true.)
    call require(info == psb_success_, 'Gram X insertion')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'Gram X assembly')
    if (trial == 1) then
      call psb_geall(y, desc, info, n=n-1)
      call require(info == psb_success_, 'Gram Y allocation')
      call psb_geins(nr, [1,2,3]*1_psb_lpk_, a(:,2:n), y, desc, info, local=.true.)
      call require(info == psb_success_, 'Gram Y insertion')
      call psb_geasb(y, desc, info, mold=mold)
      call require(info == psb_success_, 'Gram Y assembly')
      expected = matmul(transpose(a),a(:,2:n))
      call psb_gedots(x, y, gram, desc, info)
      call require(info == psb_success_, 'global Gram product')
      call require(all(gram == copies*expected), 'global Gram values')
      if (desc%is_repl() .and. me /= psb_root_) expected = 0
      call psb_gedots(x, y, gram, desc, info, global=.false.)
      call require(info == psb_success_, 'local Gram product')
      call require(all(gram == expected), 'local Gram values')
      call psb_gefree(y, desc, info)
      call require(info == psb_success_, 'Gram Y release')
    end if

#if defined(PSB_HAVE_LAPACK)
    shift = real(copies,psb_spk_)
    select case (trial)
    case (1)
      call psb_gecholeskyqr(x, r, desc, info)
    case (2)
      call psb_gecholeskyqr(x, r, desc, info, k=ione)
    case (3)
      call psb_gecholeskyqr(x, r, desc, info, k=ione, s=shift)
    case (4,6)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_)
    case (5)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_, s=shift)
    end select
    call require(info == psb_success_, 'Cholesky QR')
    call require(x%is_asb(), 'Cholesky QR assembled state')
    if (present(mold)) call require(same_type_as(x%v,mold), 'Cholesky QR format')
    call check_qr(cmplx(a,kind=psb_dpk_), cmplx(x%get_vect(),kind=psb_dpk_), &
         cmplx(r,kind=psb_dpk_), trial, real(epsilon(sone),psb_dpk_))
#endif
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'Gram X release')
  end subroutine

  subroutine test_gram_d(a, trial, mold)
    use psb_d_multivect_mod, only: vector => psb_d_multivect_type, base => psb_d_base_multivect_type
    real(psb_dpk_), intent(in) :: a(nr,n)
    integer, intent(in) :: trial
    class(base), intent(in), optional :: mold
    type(vector) :: x, y
    type(psb_d_vect_type) :: v
    real(psb_dpk_) :: xv(n)
    real(psb_dpk_) :: gram(n,n-1), expected(n,n-1)
    integer(psb_mpk_) :: copies
#if defined(PSB_HAVE_LAPACK)
    real(psb_dpk_) :: r(n,n)
    real(psb_dpk_) :: shift
#endif

    arithmetic = 'd'
    copies = merge(1_psb_mpk_,np,desc%is_repl())
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'Gram X allocation')
    call psb_geins(nr, [1,2,3]*1_psb_lpk_, a, x, desc, info, local=.true.)
    call require(info == psb_success_, 'Gram X insertion')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'Gram X assembly')
    if (trial == 1) then
      call psb_geall(y, desc, info, n=n-1)
      call require(info == psb_success_, 'Gram Y allocation')
      call psb_geins(nr, [1,2,3]*1_psb_lpk_, a(:,2:n), y, desc, info, local=.true.)
      call require(info == psb_success_, 'Gram Y insertion')
      call psb_geasb(y, desc, info, mold=mold)
      call require(info == psb_success_, 'Gram Y assembly')
      expected = matmul(transpose(a),a(:,2:n))
      call psb_gedots(x, y, gram, desc, info)
      call require(info == psb_success_, 'global Gram product')
      call require(all(gram == copies*expected), 'global Gram values')
      if (desc%is_repl() .and. me /= psb_root_) expected = 0
      call psb_gedots(x, y, gram, desc, info, global=.false.)
      call require(info == psb_success_, 'local Gram product')
      call require(all(gram == expected), 'local Gram values')
      call psb_gefree(y, desc, info)
      call require(info == psb_success_, 'Gram Y release')
      call psb_geall(v, desc, info)
      call require(info == psb_success_, 'Gram vector allocation')
      call psb_geins(nr, [1,2,3]*1_psb_lpk_, a(:,2), v, desc, info, local=.true.)
      call require(info == psb_success_, 'Gram vector insertion')
      call psb_geasb(v, desc, info)
      call require(info == psb_success_, 'Gram vector assembly')
      call psb_gedots(x, v, xv, desc, info, global=.false.)
      call require(info == psb_success_ .and. all(xv == expected(:,1)), 'local multivector-vector Gram')
      call psb_sum(ctxt, expected)
      call psb_gedots(x, v, xv, desc, info)
      call require(info == psb_success_ .and. all(xv == expected(:,1)), 'global multivector-vector Gram')
      call psb_gefree(v, desc, info)
      call require(info == psb_success_, 'Gram vector release')
    end if

#if defined(PSB_HAVE_LAPACK)
    shift = real(copies,psb_dpk_)
    select case (trial)
    case (1)
      call psb_gecholeskyqr(x, r, desc, info)
    case (2)
      call psb_gecholeskyqr(x, r, desc, info, k=ione)
    case (3)
      call psb_gecholeskyqr(x, r, desc, info, k=ione, s=shift)
    case (4,6)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_)
    case (5)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_, s=shift)
    end select
    call require(info == psb_success_, 'Cholesky QR')
    call require(x%is_asb(), 'Cholesky QR assembled state')
    if (present(mold)) call require(same_type_as(x%v,mold), 'Cholesky QR format')
    call check_qr(cmplx(a,kind=psb_dpk_), cmplx(x%get_vect(),kind=psb_dpk_), &
         cmplx(r,kind=psb_dpk_), trial, epsilon(done))
#endif
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'Gram X release')
  end subroutine

  subroutine test_gram_c(a, trial, mold)
    use psb_c_multivect_mod, only: vector => psb_c_multivect_type, base => psb_c_base_multivect_type
    complex(psb_spk_), intent(in) :: a(nr,n)
    integer, intent(in) :: trial
    class(base), intent(in), optional :: mold
    type(vector) :: x, y
    complex(psb_spk_) :: gram(n,n-1), expected(n,n-1)
    integer(psb_mpk_) :: copies
#if defined(PSB_HAVE_LAPACK)
    complex(psb_spk_) :: r(n,n)
    real(psb_spk_) :: shift
#endif

    arithmetic = 'c'
    copies = merge(1_psb_mpk_,np,desc%is_repl())
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'Gram X allocation')
    call psb_geins(nr, [1,2,3]*1_psb_lpk_, a, x, desc, info, local=.true.)
    call require(info == psb_success_, 'Gram X insertion')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'Gram X assembly')
    if (trial == 1) then
      call psb_geall(y, desc, info, n=n-1)
      call require(info == psb_success_, 'Gram Y allocation')
      call psb_geins(nr, [1,2,3]*1_psb_lpk_, a(:,2:n), y, desc, info, local=.true.)
      call require(info == psb_success_, 'Gram Y insertion')
      call psb_geasb(y, desc, info, mold=mold)
      call require(info == psb_success_, 'Gram Y assembly')
      expected = matmul(conjg(transpose(a)),a(:,2:n))
      call psb_gedots(x, y, gram, desc, info)
      call require(info == psb_success_, 'global Gram product')
      call require(all(gram == copies*expected), 'global Gram values')
      if (desc%is_repl() .and. me /= psb_root_) expected = 0
      call psb_gedots(x, y, gram, desc, info, global=.false.)
      call require(info == psb_success_, 'local Gram product')
      call require(all(gram == expected), 'local Gram values')
      call psb_gefree(y, desc, info)
      call require(info == psb_success_, 'Gram Y release')
    end if

#if defined(PSB_HAVE_LAPACK)
    shift = real(copies,psb_spk_)
    select case (trial)
    case (1)
      call psb_gecholeskyqr(x, r, desc, info)
    case (2)
      call psb_gecholeskyqr(x, r, desc, info, k=ione)
    case (3)
      call psb_gecholeskyqr(x, r, desc, info, k=ione, s=shift)
    case (4,6)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_)
    case (5)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_, s=shift)
    end select
    call require(info == psb_success_, 'Cholesky QR')
    call require(x%is_asb(), 'Cholesky QR assembled state')
    if (present(mold)) call require(same_type_as(x%v,mold), 'Cholesky QR format')
    call check_qr(cmplx(a,kind=psb_dpk_), cmplx(x%get_vect(),kind=psb_dpk_), &
         cmplx(r,kind=psb_dpk_), trial, real(epsilon(sone),psb_dpk_))
#endif
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'Gram X release')
  end subroutine

  subroutine test_gram_z(a, trial, mold)
    use psb_z_multivect_mod, only: vector => psb_z_multivect_type, base => psb_z_base_multivect_type
    complex(psb_dpk_), intent(in) :: a(nr,n)
    integer, intent(in) :: trial
    class(base), intent(in), optional :: mold
    type(vector) :: x, y
    complex(psb_dpk_) :: gram(n,n-1), expected(n,n-1)
    integer(psb_mpk_) :: copies
#if defined(PSB_HAVE_LAPACK)
    complex(psb_dpk_) :: r(n,n)
    real(psb_dpk_) :: shift
#endif

    arithmetic = 'z'
    copies = merge(1_psb_mpk_,np,desc%is_repl())
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'Gram X allocation')
    call psb_geins(nr, [1,2,3]*1_psb_lpk_, a, x, desc, info, local=.true.)
    call require(info == psb_success_, 'Gram X insertion')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'Gram X assembly')
    if (trial == 1) then
      call psb_geall(y, desc, info, n=n-1)
      call require(info == psb_success_, 'Gram Y allocation')
      call psb_geins(nr, [1,2,3]*1_psb_lpk_, a(:,2:n), y, desc, info, local=.true.)
      call require(info == psb_success_, 'Gram Y insertion')
      call psb_geasb(y, desc, info, mold=mold)
      call require(info == psb_success_, 'Gram Y assembly')
      expected = matmul(conjg(transpose(a)),a(:,2:n))
      call psb_gedots(x, y, gram, desc, info)
      call require(info == psb_success_, 'global Gram product')
      call require(all(gram == copies*expected), 'global Gram values')
      if (desc%is_repl() .and. me /= psb_root_) expected = 0
      call psb_gedots(x, y, gram, desc, info, global=.false.)
      call require(info == psb_success_, 'local Gram product')
      call require(all(gram == expected), 'local Gram values')
      call psb_gefree(y, desc, info)
      call require(info == psb_success_, 'Gram Y release')
    end if

#if defined(PSB_HAVE_LAPACK)
    shift = real(copies,psb_dpk_)
    select case (trial)
    case (1)
      call psb_gecholeskyqr(x, r, desc, info)
    case (2)
      call psb_gecholeskyqr(x, r, desc, info, k=ione)
    case (3)
      call psb_gecholeskyqr(x, r, desc, info, k=ione, s=shift)
    case (4,6)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_)
    case (5)
      call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_, s=shift)
    end select
    call require(info == psb_success_, 'Cholesky QR')
    call require(x%is_asb(), 'Cholesky QR assembled state')
    if (present(mold)) call require(same_type_as(x%v,mold), 'Cholesky QR format')
    call check_qr(a, x%get_vect(), r, trial, epsilon(done))
#endif
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'Gram X release')
  end subroutine

  ! Each process has a halo entry for its neighbor's row. The neighbor
  ! must assemble contributions before sending back the finished row.
#if defined(PSB_HAVE_LAPACK)
  subroutine test_qr_errors()
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    type(psb_d_multivect_type) :: x
    real(psb_dpk_) :: a(nr,2), r(2,2)
    integer(psb_ipk_) :: k

    arithmetic = 'd'
    a = dzero
    a(1,1) = done
    call psb_geall(x, desc, info, n=2_psb_ipk_)
    call require(info == psb_success_, 'singular X allocation')
    call psb_geins(nr, [1,2,3]*1_psb_lpk_, a, x, desc, info, local=.true.)
    call require(info == psb_success_, 'singular X insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'singular X assembly')

    ! A local input error must reach every rank before the Gram reduction.
    k = merge(izero,ione,me == psb_root_)
    call psb_gecholeskyqr(x, r, desc, info, k=k)
    call require(info == psb_err_invalid_input_, 'invalid pass count')
    call psb_clean_errstack()
    call psb_gecholeskyqr(x, r, desc, info, s=ieee_value(done,ieee_quiet_nan))
    call require(info == psb_err_invalid_input_, 'nonfinite shift')
    call psb_clean_errstack()
    call psb_gecholeskyqr(x, r(1:1,:), desc, info)
    call require(info == psb_err_invalid_mvect_size_, 'undersized R')
    call psb_clean_errstack()
    if (np > 1) then
      call psb_gecholeskyqr(x, r, desc, info, s=real(me,psb_dpk_))
      call require(info == psb_err_invalid_input_, 'inconsistent shift')
      call psb_clean_errstack()
    end if
    call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_, s=dzero)
    call require(info == psb_err_invalid_mvect_state_, 'singular unshifted Gram matrix')
    call psb_clean_errstack()
    call require(all(x%get_vect() == a), 'failure before first solve')
    call psb_gecholeskyqr(x, r, desc, info, k=3_psb_ipk_)
    call require(info == psb_err_invalid_mvect_state_, 'singular Gram matrix after shifted pass')
    call psb_clean_errstack()
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'singular X release')
  end subroutine
#endif

  ! Row one is shared. Each rank also owns one private row.
  subroutine overlap_parts(row, m, nproc, owners, count)
    integer(psb_lpk_), intent(in) :: row, m
    integer(psb_ipk_), intent(in) :: nproc
    integer(psb_ipk_), intent(out) :: owners(*), count
    integer(psb_ipk_) :: i
    if (row == 1) then
      count = nproc
      owners(1:count) = [(i,i=0,nproc-1)]
    else
      count = 1
      owners(1) = int(row-2,psb_ipk_)
    end if
  end subroutine

  subroutine test_overlap()
    type(psb_d_multivect_type) :: x
#if defined(PSB_HAVE_CUDA)
    type(psb_d_multivect_cuda) :: dmold
    type(psb_i_vect_cuda) :: imold
#endif
    integer(psb_lpk_) :: own, neighbor
    real(psb_dpk_) :: a(3,2), gram(2,2), expected(2,2), r(2,2)
    real(psb_dpk_), parameter :: tol = 100*epsilon(done)

    arithmetic = 'd'
    own = me+2
    neighbor = mod(me+1,np)+2
    ! The shared row makes the sum of local sizes exceed the global size.
    call psb_cdall(ctxt, desc, info, mg=int(np+1,psb_lpk_), parts=overlap_parts)
    call require(info == psb_success_, 'overlap allocation')
    call psb_cdins(ione, [own], [neighbor], desc, info)
    call require(info == psb_success_, 'overlap halo index')
#if defined(PSB_HAVE_CUDA)
    call psb_cdasb(desc, info, mold=imold)
#else
    call psb_cdasb(desc, info)
#endif
    call require(info == psb_success_, 'overlap assembly')
    a = dzero
    a(1,1) = done
    a(2,2) = own-1
    a(3,2) = neighbor-1
    call psb_geall(x, desc, info, n=2_psb_ipk_)
    call require(info == psb_success_, 'overlap X allocation')
    call psb_geins(2_psb_ipk_, [lone,own], a(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overlap X insertion')
#if defined(PSB_HAVE_CUDA)
    call psb_geasb(x, desc, info, mold=dmold)
#else
    call psb_geasb(x, desc, info)
#endif
    call require(info == psb_success_, 'overlap X assembly')
    expected = dzero
    expected(1,1) = done
    expected(2,2) = real(np,psb_dpk_)*(np+1)*(2*np+1)/6
    call psb_gedots(x, x, gram, desc, info)
    call require(info == psb_success_ .and. maxval(abs(gram-expected)) < tol, 'overlap Gram')
#if defined(PSB_HAVE_LAPACK)
    call psb_gecholeskyqr(x, r, desc, info)
    call require(info == psb_success_, 'overlap Cholesky QR')
    call require(maxval(abs(matmul(x%get_vect(),r)-a)) < tol*np, 'overlap and halo reconstruction')
#endif
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overlap X release')
    call psb_cdfree(desc, info)
    call require(info == psb_success_, 'overlap release')
  end subroutine

  subroutine test_halo()
    type(psb_d_multivect_type) :: x
    integer(psb_lpk_) :: own, neighbor
    real(psb_dpk_) :: values(2,n), expected(2,n)

    arithmetic = 'd'
    own = me+1
    neighbor = mod(me+1,np)+1
    call psb_cdall(ctxt, desc, info, nl=ione)
    call require(info == psb_success_, 'halo allocation')
    call psb_cdins(ione, [own], [neighbor], desc, info)
    call require(info == psb_success_, 'halo indices')
    call psb_geall(x, desc, info, n=n, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'halo multivector allocation')
    values(1,:) = own*[1,2,3]
    values(2,:) = neighbor*[4,3,2]
    call psb_geins(2_psb_ipk_, [own,neighbor], values, x, desc, info)
    call require(info == psb_success_, 'mixed local and halo insertion')
    call psb_cdasb(desc, info)
    call require(info == psb_success_, 'halo descriptor assembly')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'halo assembly')
    expected(1,:) = 5*own
    expected(2,:) = 5*neighbor
    call require(all(x%get_vect() == expected), 'owner and halo values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'halo multivector release')
    call psb_cdfree(desc, info)
    call require(info == psb_success_, 'halo descriptor release')
  end subroutine

  subroutine require(ok, stage)
    logical, intent(in) :: ok
    character(*), intent(in) :: stage
    if (ok) return
    write(psb_err_unit,'(a,i0,5a,i0)') 'Rank ', me, ' [', arithmetic, '] failed ', stage, ', info=', info
    call psb_abort(ctxt)
    stop 1
  end subroutine

  subroutine test_i()
    use psb_i_multivect_mod, only: vector => psb_i_multivect_type, base => psb_i_base_multivect_type
    integer(psb_ipk_) :: values(batch,n), expected(nr,n)
    integer(psb_ipk_), parameter :: unit = 1
    character, parameter :: tag = 'i'
#if defined(PSB_HAVE_CUDA)
    type(psb_i_multivect_cuda) :: mold
#else
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
#endif
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine

#if !defined(PSB_HAVE_CUDA)
  subroutine test_l()
    use psb_l_multivect_mod, only: vector => psb_l_multivect_type, base => psb_l_base_multivect_type
    integer(psb_lpk_) :: values(batch,n), expected(nr,n)
    integer(psb_lpk_), parameter :: unit = 1
    character, parameter :: tag = 'l'
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine
#endif

  subroutine test_s()
    use psb_s_multivect_mod, only: vector => psb_s_multivect_type, base => psb_s_base_multivect_type
    real(psb_spk_) :: values(batch,n), expected(nr,n)
    real(psb_spk_), parameter :: unit = 1
    character, parameter :: tag = 's'
#if defined(PSB_HAVE_CUDA)
    type(psb_s_multivect_cuda) :: mold
#else
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
#endif
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine

  subroutine test_d()
    use psb_d_multivect_mod, only: vector => psb_d_multivect_type, base => psb_d_base_multivect_type
    real(psb_dpk_) :: values(batch,n), expected(nr,n)
    real(psb_dpk_), parameter :: unit = 1
    character, parameter :: tag = 'd'
#if defined(PSB_HAVE_CUDA)
    type(psb_d_multivect_cuda) :: mold
#else
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
#endif
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine

  subroutine test_c()
    use psb_c_multivect_mod, only: vector => psb_c_multivect_type, base => psb_c_base_multivect_type
    complex(psb_spk_) :: values(batch,n), expected(nr,n)
    complex(psb_spk_), parameter :: unit = (1,-1)
    character, parameter :: tag = 'c'
#if defined(PSB_HAVE_CUDA)
    type(psb_c_multivect_cuda) :: mold
#else
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
#endif
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine

  subroutine test_z()
    use psb_z_multivect_mod, only: vector => psb_z_multivect_type, base => psb_z_base_multivect_type
    complex(psb_dpk_) :: values(batch,n), expected(nr,n)
    complex(psb_dpk_), parameter :: unit = (1,-1)
    character, parameter :: tag = 'z'
#if defined(PSB_HAVE_CUDA)
    type(psb_z_multivect_cuda) :: mold
#else
    ! A distinct dynamic type forces conversion even in a CPU-only build.
    type, extends(base) :: converted
    end type
    type(converted) :: mold
#endif
    type(vector) :: x, copy, moved
    integer(psb_lpk_) :: indices(batch), offset
    integer(psb_ipk_) :: mode, policy
    integer(psb_mpk_) :: source

    arithmetic = tag
    offset = int(np-1, psb_lpk_)*nr

    ! By default each process ignores global rows owned by other ranks.
    call psb_geall(x, desc, info, n=n)
    call require(info == psb_success_, 'default allocation')
    values(1,:) = unit*[1,2,3]
    call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'default insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'default assembly')
    expected = 0
    if (me == 0) expected(1,:) = values(1,:)
    call require(all(x%get_vect() == expected), 'default values')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'default release')

    ! Only rank zero sends. A second batch grows the buffer while preserving
    ! the first row. The last owner combines local and incoming contributions.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_add_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ADD allocation')
    values(1,:) = unit*[1,2,3]
    values(2,:) = unit*[4,5,6]
    values(3,:) = unit*[7,8,9]
    call psb_geins(nr, [1,2,1]*1_psb_lpk_, values(1:nr,:), x, desc, info, local=.true.)
    call require(info == psb_success_, 'local ADD insertion')
    if (me == 0) then
      call psb_geins(ione, [offset+3], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'first ADD insertion')
      indices = offset+2
      values = spread(unit*[1,-2,3], dim=1, ncopies=batch)
      call psb_geins(batch, indices, values, x, desc, info)
      call require(info == psb_success_, 'large ADD insertion')
    end if
    call psb_geasb(x, desc, info, n=n, mold=mold)
    call require(info == psb_success_, 'ADD assembly')
    expected(1,:) = unit*[8,10,12]
    expected(2,:) = unit*[4,5,6]
    expected(3,:) = 0
    if (me == np-1) then
      expected(2,:) = expected(2,:) + batch*unit*[1,-2,3]
      expected(3,:) = unit*[1,2,3]
    end if
    call require(all(x%get_vect() == expected), 'ADD values')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'repeat assembly')
    call require(all(x%get_vect() == expected), 'no replay of remote rows')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ADD release')

    ! Local values precede incoming sources in rank order. On the last rank
    ! the winning row must therefore come from the penultimate rank.
    policy = merge(psb_dupl_add_, psb_dupl_ovwrt_, psb_get_vasb_newins())
    call psb_geall(x, desc, info, n=n, dupl=policy, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'overwrite allocation')
    values(1,:) = unit*[-4,5,6]
    values(2,:) = (me+1)*unit*[3,0,-1]
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'overwrite insertion')
    if (.not.psb_get_vasb_newins()) then
      call psb_geasb(x, desc, info, dupl=psb_dupl_add_)
      call require(info == psb_err_invalid_input_, 'reject a late policy change')
      call psb_clean_errstack()
    end if
    call psb_geasb(x, desc, info, mold=mold, n=n, dupl=psb_dupl_ovwrt_)
    call require(info == psb_success_, 'overwrite assembly')
    call require(same_type_as(x%v,mold), 'mold conversion')
    call require(x%is_asb(), 'assembled state after conversion')
    call require(x%get_dupl() == psb_dupl_ovwrt_, 'overwrite policy after conversion')
    expected = 0
    if (me == np-1) expected(1,:) = max(1,np-1)*unit*[3,0,-1]
    call require(all(x%get_vect() == expected), 'overwrite order')
    call x%reinit(info)
    call require(info == psb_success_, 'update initialization')
    call psb_geins(2_psb_ipk_, [offset+1,offset+1], values(1:2,:), x, desc, info)
    call require(info == psb_success_, 'update insertion')
    call psb_geasb(x, desc, info)
    call require(info == psb_success_, 'update assembly')
    call require(all(x%get_vect() == expected), 'update order')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'overwrite release')

    ! A ring sends every row to a different owner when np > 1.
    call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=psb_matbld_remote_)
    call require(info == psb_success_, 'ring allocation')
    indices(1) = int(mod(me+1,np),psb_lpk_)*nr + 2
    values(1,:) = (me+1)*unit*[-2,1,7]
    call psb_geins(ione, indices(1:1), values(1:1,:), x, desc, info)
    call require(info == psb_success_, 'ring insertion')
    call x%clone(copy, info)
    call require(info == psb_success_, 'clone before assembly')
    call psb_swap_multivect(copy, moved, info)
    call require(info == psb_success_, 'swap before assembly')
    call psb_geasb(x, desc, info, mold=mold)
    call require(info == psb_success_, 'ring assembly')
    call psb_geasb(moved, desc, info)
    call require(info == psb_success_, 'copied ring assembly')
    expected = 0
    expected(2,:) = (mod(me+np-1,np)+1)*unit*[-2,1,7]
    call require(all(x%get_vect() == expected), 'ring values')
    call x%reinit(info)
    call require(info == psb_success_, 'duplicate update initialization')
    if (me == 0) then
      values(1,:) = 0
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'zero update')
    end if
    if (me == np-1) then
      values(1,:) = unit
      call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
      call require(info == psb_success_, 'duplicate update')
    end if
    call psb_geasb(x, desc, info)
    call require(info == psb_err_duplicate_coo, 'duplicate during update')
    call psb_clean_errstack()
    call require(all(moved%get_vect() == expected), 'copied ring values')
    call require(moved%get_dupl() == psb_dupl_err_, 'copied ring policy')
    call psb_gefree(moved, desc, info)
    call require(info == psb_success_, 'copied ring release')
    call psb_gefree(x, desc, info)
    call require(info == psb_success_, 'ring release')

    ! Only rank zero owns the duplicate. An all-zero row still counts as a
    ! first insertion. Every rank must report the error before halo exchange.
    do mode = psb_matbld_noremote_, psb_matbld_remote_
      call psb_geall(x, desc, info, n=n, dupl=psb_dupl_err_, bldmode=mode)
      call require(info == psb_success_, 'duplicate allocation')
      if (me == 0) then
        values(1,:) = 0
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'zero insertion')
      end if
      source = merge(np-1, 0, mode == psb_matbld_remote_)
      if (me == source) then
        values(1,:) = unit*[1,2,3]
        call psb_geins(ione, [1_psb_lpk_], values(1:1,:), x, desc, info)
        call require(info == psb_success_, 'duplicate insertion')
      end if
      call psb_geasb(x, desc, info)
      call require(info == psb_err_duplicate_coo, 'collective duplicate error')
      call psb_clean_errstack()
      call psb_gefree(x, desc, info)
      call require(info == psb_success_, 'duplicate release')
    end do
  end subroutine
end program
