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
!  Sorting routines
!  References:
!  D. Knuth
!  The Art of Computer Programming, vol. 3
!  Addison-Wesley
!  
!  Aho, Hopcroft, Ullman
!  Data Structures and Algorithms
!  Addison-Wesley
!
module psb_i2_hsort_x_mod
  use psb_const_mod
  use psb_e_hsort_mod
  use psb_m_hsort_mod
  use psb_i2_hsort_mod
  use psb_realloc_mod

  type psb_i2_heap
    integer(psb_ipk_) :: dir
    integer(psb_ipk_) :: last    
    integer(psb_ipk_) :: size
    integer(psb_i2pk_), allocatable    :: keys(:)
  contains
    procedure, pass(heap) :: init       => psb_i2_init_heap
    procedure, pass(heap) :: howmany    => psb_i2_howmany
    procedure, pass(heap) :: insert     => psb_i2_insert_heap
    procedure, pass(heap) :: get_first  => psb_i2_heap_get_first
    procedure, pass(heap) :: dump       => psb_i2_dump_heap
    procedure, pass(heap) :: free       => psb_i2_free_heap   
    procedure, pass(heap) :: get_size   => psb_i2_heap_get_size
    procedure, pass(heap) :: set_size   => psb_i2_heap_set_size
  end type psb_i2_heap

  type psb_i2_idx_heap
    integer(psb_ipk_) :: dir
    integer(psb_ipk_) :: last
    integer(psb_ipk_) :: size
    integer(psb_i2pk_), allocatable    :: keys(:)
    integer(psb_ipk_), allocatable :: idxs(:)
  contains
    procedure, pass(heap) :: init       => psb_i2_idx_init_heap
    procedure, pass(heap) :: howmany    => psb_i2_idx_howmany
    procedure, pass(heap) :: insert     => psb_i2_idx_insert_heap
    procedure, pass(heap) :: get_first  => psb_i2_idx_heap_get_first
    procedure, pass(heap) :: dump       => psb_i2_idx_dump_heap
    procedure, pass(heap) :: free       => psb_i2_idx_free_heap   
    procedure, pass(heap) :: get_size   => psb_i2_idx_heap_get_size
    procedure, pass(heap) :: set_size   => psb_i2_idx_heap_set_size
  end type psb_i2_idx_heap


contains
  
  subroutine psb_i2_heap_set_size(heap,size)
    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(in)   :: size
    heap%size = size
  end subroutine psb_i2_heap_set_size
  
  function psb_i2_heap_get_size(heap) result(size)
    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_)  :: size
    size = heap%size 
  end function psb_i2_heap_get_size

  subroutine psb_i2_init_heap(heap,info,dir)
    implicit none 
    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)            :: info
    integer(psb_ipk_), intent(in), optional   :: dir

    info = psb_success_
    heap%last=0
    if (present(dir)) then 
      heap%dir = dir
    else
      heap%dir = psb_sort_up_
    endif
    select case(heap%dir) 
    case (psb_sort_up_,psb_sort_down_,psb_asort_up_,psb_asort_down_)
      ! ok, do nothing
    case default
      write(psb_err_unit,*) 'Invalid direction, defaulting to psb_sort_up_'
      heap%dir = psb_sort_up_
    end select
    call psb_ensure_size(psb_heap_resize,heap%keys,info)
    call heap%set_size(psb_heap_resize)
    return
  end subroutine psb_i2_init_heap


  function psb_i2_howmany(heap) result(res)
    implicit none 
    class(psb_i2_heap), intent(in) :: heap
    integer(psb_ipk_) :: res
    res  = heap%last
  end function psb_i2_howmany

  subroutine psb_i2_insert_heap(key,heap,info)
    use psb_realloc_mod, only : psb_ensure_size
    implicit none 

    integer(psb_i2pk_), intent(in)              :: key
    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)                       :: info

    info = psb_success_
    if (heap%last < 0) then 
      write(psb_err_unit,*) 'Invalid last in heap ',heap%last
      info = heap%last
      return
    endif

    if ((heap%last+1) > heap%size) then
      call psb_ensure_size(heap%last+1,heap%keys,info)
      heap%size = size(heap%keys)
    end if
    if (info /= psb_success_) then 
      write(psb_err_unit,*) 'Memory allocation failure in heap_insert'
      info = -5
      return
    end if
    call psi_insert_heap(key,&
         & heap%last,heap%keys,heap%dir,info)

    return
  end subroutine psb_i2_insert_heap

  subroutine psb_i2_heap_get_first(key,heap,info)
    implicit none 

    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)     :: info
    integer(psb_i2pk_), intent(out)       :: key


    info = psb_success_

    call psi_heap_get_first(key,&
         & heap%last,heap%keys,heap%dir,info)

    return
  end subroutine psb_i2_heap_get_first

  subroutine psb_i2_dump_heap(iout,heap,info)

    implicit none 
    class(psb_i2_heap), intent(in) :: heap
    integer(psb_ipk_), intent(out)    :: info
    integer(psb_ipk_), intent(in)     :: iout

    info = psb_success_
    if (iout < 0) then
      write(psb_err_unit,*) 'Invalid file '
      info =-1
      return
    end if

    write(iout,*) 'Heap direction ',heap%dir
    write(iout,*) 'Heap size      ',heap%last
    if ((heap%last > 0).and.((.not.allocated(heap%keys)).or.&
         & (size(heap%keys)<heap%last))) then
      write(iout,*) 'Inconsistent size/allocation status!!'
    else
      write(iout,*) heap%keys(1:heap%last)
    end if
  end subroutine psb_i2_dump_heap

  subroutine psb_i2_free_heap(heap,info)
    implicit none 
    class(psb_i2_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)           :: info

    info=psb_success_
    if (allocated(heap%keys)) deallocate(heap%keys,stat=info)
    heap%last = -1
    call heap%set_size(-1_psb_ipk_)

  end subroutine psb_i2_free_heap

  subroutine psb_i2_idx_heap_set_size(heap,size)
    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(in)   :: size
    heap%size = size
  end subroutine psb_i2_idx_heap_set_size
  
  function psb_i2_idx_heap_get_size(heap) result(size)
    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_)  :: size
    size = heap%size 
  end function psb_i2_idx_heap_get_size

  subroutine psb_i2_idx_init_heap(heap,info,dir)
    use psb_realloc_mod, only : psb_ensure_size
    implicit none 
    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)            :: info
    integer(psb_ipk_), intent(in), optional   :: dir

    info = psb_success_
    heap%last=0
    if (present(dir)) then 
      heap%dir = dir
    else
      heap%dir = psb_sort_up_
    endif
    select case(heap%dir) 
    case (psb_sort_up_,psb_sort_down_,psb_asort_up_,psb_asort_down_)
      ! ok, do nothing
    case default
      write(psb_err_unit,*) 'Invalid direction, defaulting to psb_sort_up_'
      heap%dir = psb_sort_up_
    end select

    call psb_ensure_size(psb_heap_resize,heap%keys,info)
    call psb_ensure_size(psb_heap_resize,heap%idxs,info)
    call heap%set_size(psb_heap_resize)
    return
  end subroutine psb_i2_idx_init_heap


  function psb_i2_idx_howmany(heap) result(res)
    implicit none 
    class(psb_i2_idx_heap), intent(in) :: heap
    integer(psb_ipk_) :: res
    res  = heap%last
  end function psb_i2_idx_howmany

  subroutine psb_i2_idx_insert_heap(key,index,heap,info)
    use psb_realloc_mod, only : psb_ensure_size
    implicit none 

    integer(psb_i2pk_), intent(in)              :: key
    integer(psb_ipk_), intent(in)                        :: index
    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)                       :: info

    info = psb_success_
    if (heap%last < 0) then 
      write(psb_err_unit,*) 'Invalid last in heap ',heap%last
      info = heap%last
      return
    endif

    if ((heap%last+1) > heap%size) then
      call psb_ensure_size(heap%last+1,heap%keys,info)
      if (info == psb_success_) &
           & call psb_ensure_size(heap%last+1,heap%idxs,info)
      heap%size = size(heap%keys)
    end if
    if (info /= psb_success_) then 
      write(psb_err_unit,*) 'Memory allocation failure in heap_insert'
      info = -5
      return
    end if
    call psi_idx_insert_heap(key,index,&
         & heap%last,heap%keys,heap%idxs,heap%dir,info)

    return
  end subroutine psb_i2_idx_insert_heap

  subroutine psb_i2_idx_heap_get_first(key,index,heap,info)
    implicit none 

    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)       :: index
    integer(psb_ipk_), intent(out)       :: info
    integer(psb_i2pk_), intent(inout)       :: key


    info = psb_success_

    call psi_idx_heap_get_first(key,index,&
         & heap%last,heap%keys,heap%idxs,heap%dir,info)

    return
  end subroutine psb_i2_idx_heap_get_first

  subroutine psb_i2_idx_dump_heap(iout,heap,info)

    implicit none 
    class(psb_i2_idx_heap), intent(in) :: heap
    integer(psb_ipk_), intent(out)    :: info
    integer(psb_ipk_), intent(in)     :: iout

    info = psb_success_
    if (iout < 0) then
      write(psb_err_unit,*) 'Invalid file '
      info =-1
      return
    end if

    write(iout,*) 'Heap direction ',heap%dir
    write(iout,*) 'Heap size      ',heap%last
    if ((heap%last > 0).and.((.not.allocated(heap%keys)).or.&
         & (size(heap%keys)<heap%last))) then
      write(iout,*) 'Inconsistent size/allocation status!!'
    else    if ((heap%last > 0).and.((.not.allocated(heap%idxs)).or.&
         & (size(heap%idxs)<heap%last))) then
      write(iout,*) 'Inconsistent size/allocation status!!'
    else
      write(iout,*) heap%keys(1:heap%last)
      write(iout,*) heap%idxs(1:heap%last)
    end if
  end subroutine psb_i2_idx_dump_heap

  subroutine psb_i2_idx_free_heap(heap,info)
    implicit none 
    class(psb_i2_idx_heap), intent(inout) :: heap
    integer(psb_ipk_), intent(out)           :: info

    info=psb_success_
    if (allocated(heap%keys)) deallocate(heap%keys,stat=info)
    if ((info == psb_success_).and.(allocated(heap%idxs))) &
         & deallocate(heap%idxs,stat=info)
    heap%last = -1
    call heap%set_size(-1_psb_ipk_)
  end subroutine psb_i2_idx_free_heap

end module psb_i2_hsort_x_mod
