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
! Test o the the multivector assembly interfaces on a block distribution.
! It tests all the possible way of assembly, and the passage to GPU, to 
! verify that the setup doesn't get lost in conversion.
program psb_multivector_test
  use psb_base_mod
#if defined(PSB_HAVE_CUDA)
  use psb_cuda_mod, only: psb_cuda_init, psb_cuda_exit, psb_i_multivect_cuda, &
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

  call psb_cdfree(desc, info)
  call require(info == psb_success_, 'descriptor release')
  if (np > 1) call test_halo()
  call psb_barrier(ctxt)
  if (me == psb_root_) write(psb_out_unit,'(a,i0)') 'Multivector assembly passed, MPI ranks = ', np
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

  ! Each process has a halo entry for its neighbor's row. The neighbor
  ! must assemble contributions before sending back the finished row.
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
